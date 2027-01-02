"""
    TemporalCodec

Lossless compression of timestamped multigraph event streams `(t, u, v)` (e-mail, messaging, Q&A replies,
wall posts). Events with the same timestamp and sender form a group (one message to a recipient set).
Groups are coded in time order with adaptive context models mixed by logistic mixing, candidate-list
mixing for people and pairs, and a 64-bit range coder.

    bytes  = encode_events(events)          # events :: Vector{NTuple{3,Int64}}
    events = decode_events(bytes)           # sorted events, identical to sort(events)

    bytes  = encode_events(events; candidates=4096)              # rank more recent pairs: slower, slightly smaller
    bytes  = encode_events(events; random_access=true)           # independent time blocks of ~10k events + index
    bytes  = encode_events(events; random_access=true, block_events=1_000, dictionary=:on)   # smaller blocks, pair dictionary
    bytes  = encode_events(events; model=:sender)                # sender-first coder (default :auto tries both, keeps the smaller)
    window = decode_window(bytes, t_from, t_to)                  # decodes only the blocks overlapping the window
    file_info(bytes)                                             # settings and block index

Fast search (fixed tables, blocks of 32 events; larger files, look-ups in microseconds, integer arithmetic only):

    bytes = encode_fast(events; by=:sender)                      # or :recipient, :time, :both
    f     = FastFile(bytes)                                      # open once
    person_events(f, person)                                     # all events of one person
    window_events(f, t_from, t_to)                               # all events in a time window

Command line: `bin/temporal_codec.jl` (encode, decode, info).

Two coders share these parts: the "E20" pair coder (who talks to whom, predicted as a pair) and the sender-first
coder (senders of a timestamp in id order, then recipients given the sender). Every coded value depends only on already decoded state, so the
decoder rebuilds the same probabilities. Floating-point results must be identical in encoder and decoder:
decode a file with the same Julia version on the same kind of CPU that encoded it.
"""
module TemporalCodec

export encode_events, decode_events, decode_window, EventFile, file_info, ideal_bits, load_events, save_events,
       encode_fast, FastFile, person_events, person_events!, window_events, window_events!, isfast

using ..Compression: cand_encode, cand_decode

# =====================================================================================================
# Atoms and context hashing. A context is a base (an atom, or a tuple of atoms) plus a rest tuple, as in
# the tuple contexts of the reference model; strings are interned atoms, distinct from all integers.
# =====================================================================================================
const _SID = Dict{String,Int64}()
const STRBASE = Int64(1) << 62
sa(s::AbstractString) = get!(_SID, String(s), STRBASE + length(_SID))
@inline isstr(x::Int64) = x >= STRBASE

const KM = 0x9E3779B97F4A7C15
@inline hm(h::UInt64, x::Integer) = (h = (h ⊻ (Int64(x) % UInt64)) * KM; h ⊻ (h >> 29))
@inline function fm(h::UInt64)
    h ⊻= h >> 33; h *= 0xff51afd7ed558ccd; h ⊻= h >> 33; h *= 0xc4ceb9fe1a85ec53; h ⊻ (h >> 33)
end
@inline function hrest(h::UInt64, rest::Tuple, n::Int)
    h = hm(h, n)
    for i in 1:n
        h = hm(h, rest[i])
    end
    h
end
@inline function htup(h::UInt64, t::Tuple, n::Int)
    h = hm(hm(h, 2), n)
    for i in 1:n
        h = hm(h, t[i])
    end
    h
end
const SEEDC = 0x51ed270b7a3c94d1
const SEEDW = 0x2545F4914F6CDD1D

const A_F = sa("F"); const A_EMPTY = sa("")

# keys for (base, rest): full context, base-minus-last (only for tuple bases of length > 1), family context
@inline function ckeys(base::Int64, rest::Tuple)
    k0 = fm(hrest(hm(hm(SEEDC, 1), base), rest, length(rest)))
    kF = fm(hrest(hm(hm(hm(hm(SEEDC, 2), 2), A_F), base), rest, min(2, length(rest))))
    r1 = (length(rest) >= 1 && isstr(Int64(rest[1]))) ? Int64(rest[1]) : A_EMPTY
    return k0, false, UInt64(0), kF, base, r1
end
@inline function ckeys(base::Tuple, rest::Tuple)
    nb = length(base)
    k0 = fm(hrest(htup(SEEDC, base, nb), rest, length(rest)))
    has1 = nb > 1
    k1 = has1 ? fm(hrest(htup(SEEDC, base, nb - 1), rest, length(rest))) : UInt64(0)
    fam = Int64(base[1])
    kF = fm(hrest(hm(hm(hm(hm(SEEDC, 2), 2), A_F), fam), rest, min(2, length(rest))))
    r1 = (length(rest) >= 1 && isstr(Int64(rest[1]))) ? Int64(rest[1]) : A_EMPTY
    return k0, has1, k1, kF, fam, r1
end
@inline tkey(t::Tuple) = fm(htup(0x0badc0ffee, t, length(t)))

# =====================================================================================================
# Coder: ideal code length (encoder only), or a 64-bit range coder with carry propagation.
# =====================================================================================================
const PB = 24; const PT = Int64(1) << PB
const MASK = typemax(UInt64); const TOP = UInt64(1) << 56; const SH = 56
const IDEAL = 0; const RCENC = 1; const RCDEC = 2

# Two coders on the same stream, each writing its own output. They meet after 1/16, 2/16, ... of the events and compare
# costs; one that is clearly behind stops. The result does not depend on which of them runs faster.
mutable struct Race
    n::Int; cost::Matrix{Float64}; done::Vector{Int}; lost::Vector{Bool}; lock::Threads.Condition
end
const RACE_STEPS = 16
Race(n::Int) = Race(n, zeros(2, RACE_STEPS), [0, 0], [false, false], Threads.Condition())
struct RaceLost <: Exception end

mutable struct Coder
    mode::Int
    enc::Bool
    cost::Float64
    low::UInt128; rng::UInt64; cache::UInt64; csize::Int; out::Vector{UInt8}
    d::Vector{UInt8}; p::Int; c::UInt64; r::UInt64
    trace::Bool; tk::Vector{UInt8}; tv::Vector{Int64}; tc::Vector{Float64}
    race::Union{Nothing,Race}; lane::Int; next::Int          # the race, which of the two coders this is, events at the next meeting
end
function Coder(mode::Int; data::Vector{UInt8}=UInt8[], trace::Bool=false)
    io = Coder(mode, mode != RCDEC, 0.0, UInt128(0), MASK, UInt64(0), 1, UInt8[], data, 2, UInt64(0), UInt64(0),
               trace, UInt8[], Int64[], Float64[], nothing, 0, typemax(Int))
    if mode == RCDEC
        for _ in 1:8
            rc_in!(io)
        end
    end
    io
end

@inline function rc_shift!(io::Coder)
    if io.low < (UInt128(0xFF) << SH) || io.low > UInt128(MASK)
        carry = UInt64(io.low >> 64); t = io.cache
        while true
            push!(io.out, UInt8((t + carry) & 0xFF)); t = UInt64(0xFF); io.csize -= 1
            io.csize == 0 && break
        end
        io.cache = UInt64((io.low >> SH) & 0xFF)
    end
    io.csize += 1
    io.low = (io.low & ((UInt128(1) << SH) - 1)) << 8
    nothing
end
@inline function rc_code!(io::Coder, cum::Int64, freq::Int64, tot::Int64)
    r = io.rng ÷ UInt64(tot)
    io.low += UInt128(r) * UInt128(cum); io.rng = r * UInt64(freq)
    io.cost -= log2(freq / tot)
    while io.rng < TOP
        io.rng <<= 8; rc_shift!(io)
    end
    nothing
end
function rc_finish!(io::Coder)
    for _ in 1:9
        rc_shift!(io)
    end
    io.out
end
@inline function rc_in!(io::Coder)
    b = io.p <= length(io.d) ? io.d[io.p] : 0x00
    io.p += 1
    io.c = (io.c << 8) | UInt64(b)
    nothing
end
@inline function rc_target!(io::Coder, tot::Int64)
    io.r = io.rng ÷ UInt64(tot)
    return Int64(min(io.c ÷ io.r, UInt64(tot - 1)))
end
@inline function rc_consume!(io::Coder, cum::Int64, freq::Int64, tot::Int64)
    io.c -= io.r * UInt64(cum); io.rng = io.r * UInt64(freq)
    io.cost -= log2(freq / tot)
    while io.rng < TOP
        io.rng <<= 8; rc_in!(io)
    end
    nothing
end
@inline function tr!(io::Coder, k::Char, v::Integer, c0::Float64)
    if io.trace
        push!(io.tk, UInt8(k)); push!(io.tv, Int64(v)); push!(io.tc, io.cost - c0)
    end
    nothing
end

@inline q1(p1::Float64) = min(PT - 1, max(Int64(1), unsafe_trunc(Int64, p1 * PT + 0.5)))

# a bit with P(1) = p1; b is the value when encoding
@inline function bitp(io::Coder, p1::Float64, b::Int)::Int
    c0 = io.cost
    if io.mode == IDEAL
        io.cost -= log2(b == 1 ? p1 : 1 - p1)
    elseif io.mode == RCENC
        f1 = q1(p1)
        b == 0 ? rc_code!(io, Int64(0), PT - f1, PT) : rc_code!(io, PT - f1, f1, PT)
    else
        f1 = q1(p1); v = rc_target!(io, PT); b = Int(v >= PT - f1)
        rc_consume!(io, b == 1 ? PT - f1 : Int64(0), b == 1 ? f1 : PT - f1, PT)
    end
    tr!(io, 'b', b, c0)
    return b
end

# an index (0-based) into the probability vector pm[1:n]
function catp(io::Coder, pm::AbstractVector{Float64}, n::Int, v::Int)::Int
    c0 = io.cost
    if io.mode == IDEAL
        io.cost -= log2(max(pm[v+1], 1e-300))
    else
        sc = Float64(PT - n)
        if io.mode == RCENC
            cum = Int64(0); tot = Int64(0); fv = Int64(0)
            @inbounds for i in 1:n
                f = unsafe_trunc(Int64, floor(pm[i] * sc)) + 1
                i <= v && (cum += f)
                i == v + 1 && (fv = f)
                tot += f
            end
            rc_code!(io, cum, fv, tot)
        else
            tot = Int64(0)
            @inbounds for i in 1:n
                tot += unsafe_trunc(Int64, floor(pm[i] * sc)) + 1
            end
            t = rc_target!(io, tot); acc = Int64(0); x = 0; f = Int64(0)
            @inbounds while true
                f = unsafe_trunc(Int64, floor(pm[x+1] * sc)) + 1
                acc + f > t && break
                acc += f; x += 1
            end
            rc_consume!(io, acc, f, tot); v = x
        end
    end
    tr!(io, 'c', v, c0)
    return v
end

# an index (0-based) with integer frequencies fr
function freqp(io::Coder, fr::Vector{Int64}, x::Int)::Int
    c0 = io.cost
    tot = sum(fr)
    if io.mode == IDEAL
        io.cost -= log2(fr[x+1] / tot)
    elseif io.mode == RCENC
        rc_code!(io, x == 0 ? Int64(0) : sum(view(fr, 1:x)), fr[x+1], tot)
    else
        t = rc_target!(io, tot); acc = Int64(0); x = 0
        while acc + fr[x+1] <= t
            acc += fr[x+1]; x += 1
        end
        rc_consume!(io, acc, fr[x+1], tot)
    end
    tr!(io, 'f', x, c0)
    return x
end

# =====================================================================================================
# numpy-compatible pairwise summation (np.sum of a contiguous float64 vector)
# =====================================================================================================
# Sum of w[i, q] * x[i] for i in 1:n. The order of the additions decides how a file is read, so it is part of the format and written out here:
# four running sums with fused multiply-add, then the rest one by one. Never leave such a sum to @simd: the compiler would pick the order by processor.
@inline function fixed_dot(w::Matrix{Float64}, x::Vector{Float64}, q::Int, n::Int)
    a = b = c = d = 0.0; i = 0; m = n & ~3
    @inbounds while i < m
        a = fma(w[i+1, q], x[i+1], a); b = fma(w[i+2, q], x[i+2], b); c = fma(w[i+3, q], x[i+3], c); d = fma(w[i+4, q], x[i+4], d); i += 4
    end
    y = (a + c) + (b + d)
    @inbounds while i < n; i += 1; y = fma(w[i, q], x[i], y); end
    y
end
# Sum of the n >= 2 numbers a[o+1:o+n], for the same reason not Julia's `sum`: 16 running sums, the first one starting from the first two numbers
function fixed_sum(a::Array{Float64}, o::Int, n::Int)
    z = (0.0, 0.0, 0.0, 0.0); y = a[o+1] + a[o+2]; i = o + 2; e = o + n
    if n >= 18
        A = (y, 0.0, 0.0, 0.0); B = C = D = z
        four(k) = @inbounds (a[k+1], a[k+2], a[k+3], a[k+4])
        while i + 16 <= e
            A = map(+, A, four(i)); B = map(+, B, four(i + 4)); C = map(+, C, four(i + 8)); D = map(+, D, four(i + 12)); i += 16
        end
        h = map((p, q, r, s) -> ((p + q) + r) + s, A, B, C, D); y = (h[1] + h[3]) + (h[2] + h[4])
    end
    while i < e; i += 1; y += a[i]; end
    y
end
function npsum(a::AbstractVector{Float64}, lo::Int, n::Int)
    @inbounds if n < 8
        r = 0.0
        for i in 0:n-1
            r += a[lo+i]
        end
        return r
    elseif n <= 128
        r1 = a[lo]; r2 = a[lo+1]; r3 = a[lo+2]; r4 = a[lo+3]; r5 = a[lo+4]; r6 = a[lo+5]; r7 = a[lo+6]; r8 = a[lo+7]
        i = 8; lim = n - (n % 8)
        while i < lim
            r1 += a[lo+i]; r2 += a[lo+i+1]; r3 += a[lo+i+2]; r4 += a[lo+i+3]
            r5 += a[lo+i+4]; r6 += a[lo+i+5]; r7 += a[lo+i+6]; r8 += a[lo+i+7]
            i += 8
        end
        res = ((r1 + r2) + (r3 + r4)) + ((r5 + r6) + (r7 + r8))
        while i < n
            res += a[lo+i]; i += 1
        end
        return res
    else
        n2 = n ÷ 2; n2 -= n2 % 8
        return npsum(a, lo, n2) + npsum(a, lo + n2, n - n2)
    end
end
npsum(a::AbstractVector{Float64}) = npsum(a, firstindex(a), length(a))
npsum(a::AbstractVector{Float64}, n::Int) = npsum(a, firstindex(a), n)

# =====================================================================================================
# Mixed context models: per bit, 2-3 adaptive counters (fine -> coarse) mixed by a logistic mixer
# (weights per context family), then an interpolated APM.
# =====================================================================================================
const LR = 0.015; const LIM = 255; const DEEP = 3

mutable struct MM
    pk::Dict{UInt64,Int32}; pp::Vector{Float64}; pn::Vector{Int32}
    wk::Dict{UInt64,Int32}; w::Vector{Float64}
    ak::Dict{UInt64,Int32}; a::Vector{Float64}
    fk::Dict{UInt64,Vector{Int64}}
end
MM() = MM(Dict{UInt64,Int32}(), Float64[], Int32[], Dict{UInt64,Int32}(), Float64[], Dict{UInt64,Int32}(), Float64[],
          Dict{UInt64,Vector{Int64}}())

@inline st(p::Float64) = log(p / (1 - p))
@inline function sq(x::Float64)
    x > 30 && (x = 30.0); x < -30 && (x = -30.0)
    return 1 / (1 + exp(-x))
end
const APM0 = [sq((i - 16) / 2) for i in 0:32]

@inline function cidx(M::MM, k::UInt64)
    i = get(M.pk, k, Int32(0))
    if i == 0
        push!(M.pp, 0.5); push!(M.pn, Int32(0)); i = Int32(length(M.pp)); M.pk[k] = i
    end
    return Int(i)
end
@inline clampp(p::Float64) = min(max(p, 1e-4), 1 - 1e-4)

struct NoAdj end
@inline (::NoAdj)(p) = p

function mbit(M::MM, io::Coder, base, rest::Tuple, b::Int, adj=NoAdj())::Int
    k0, has1, k1, kF, fam, r1 = ckeys(base, rest)
    i0 = cidx(M, k0); i1 = has1 ? cidx(M, k1) : 0; iF = cidx(M, kF)
    pp = M.pp
    x1 = st(clampp(pp[i0]))
    if has1
        x2 = st(clampp(pp[i1])); x3 = st(clampp(pp[iF])); x4 = 0.3; nx = 4
    else
        x2 = st(clampp(pp[iF])); x3 = 0.3; x4 = 0.0; nx = 3
    end
    wkey = fm(hm(hm(hm(SEEDW, fam), r1), nx))
    wi = get(M.wk, wkey, Int32(0))
    if wi == 0
        wi = Int32(length(M.w) + 1); push!(M.w, 1.0, 0.0, 0.0); nx == 4 && push!(M.w, 0.0); M.wk[wkey] = wi
    end
    w = M.w; o = Int(wi) - 1
    @inbounds dot = w[o+1] * x1
    @inbounds dot += w[o+2] * x2
    @inbounds dot += w[o+3] * x3
    @inbounds nx == 4 && (dot += w[o+4] * x4)
    pm = sq(dot)
    ai = get(M.ak, k0, Int32(0))
    if ai == 0
        ai = Int32(length(M.a) + 1); append!(M.a, APM0); M.ak[k0] = ai
    end
    t = M.a; ao = Int(ai) - 1
    z = (max(min(dot, 7.999), -7.999) + 8) * 2; j = unsafe_trunc(Int, z); fr = z - j
    @inbounds pa = t[ao+j+1] * (1 - fr) + t[ao+j+2] * fr
    pf = (pm + 3 * pa) / 4
    pf = min(max(pf, 1 / 65536), 1 - 1 / 65536)
    pf = adj(pf)
    bb = bitp(io, pf, b)
    err = bb - pm
    @inbounds begin
        w[o+1] += LR * err * x1; w[o+2] += LR * err * x2; w[o+3] += LR * err * x3
        nx == 4 && (w[o+4] += LR * err * x4)
        r = 0.02
        t[ao+j+1] += r * (1 - fr) * (bb - t[ao+j+1]); t[ao+j+2] += r * fr * (bb - t[ao+j+2])
        pn = M.pn
        for ix in (i0, i1, iF)
            ix == 0 && continue
            pn[ix] < LIM && (pn[ix] += Int32(1))
            pp[ix] += (bb - pp[ix]) / (pn[ix] + 0.5)
        end
    end
    return bb
end

# a fair bit (context None)
@inline nbit(io::Coder, b::Int) = bitp(io, 0.5, b)

const A_u = sa("u"); const A_m = sa("m"); const A_l = sa("l"); const A_lo = sa("lo")

@inline blen(x::Integer) = x == 0 ? 0 : 64 - leading_zeros(abs(Int64(x)))

function muint(M::MM, io::Coder, base, x::Int64)::Int64
    enc = io.enc
    k = 0
    while mbit(M, io, base, (A_u, k), enc ? Int(blen(x + 1) - 1 > k) : 0) == 1
        k += 1
    end
    r = Int64(0)
    for i in k-1:-1:0
        d = k - 1 - i
        vb = enc ? Int(((x + 1) >> i) & 1) : 0
        bb = d < DEEP ? mbit(M, io, base, (A_m, k, i, r >> (i + 1)), vb) : mbit(M, io, base, (A_l, min(k, 20), i), vb)
        r |= Int64(bb) << i
    end
    return ((Int64(1) << k) | r) - 1
end

# timemodels.uint2: every mantissa bit adaptive; unary bits may use a richer context
function muint2(M::MM, io::Coder, ctx, ectx, x::Int64)::Int64
    enc = io.enc
    k = 0
    while mbit(M, io, ectx, (A_u, k), enc ? Int(blen(x + 1) - 1 > k) : 0) == 1
        k += 1
    end
    r = Int64(0)
    for i in k-1:-1:0
        d = k - 1 - i
        vb = enc ? Int(((x + 1) >> i) & 1) : 0
        bb = d < 3 ? mbit(M, io, ctx, (A_m, k, i, r >> (i + 1)), vb) : mbit(M, io, A_lo, (k > 12, i), vb)
        r |= Int64(bb) << i
    end
    return ((Int64(1) << k) | r) - 1
end

# counts-based symbol: P(x) = (count + 0.5) / (total + N/2)
function msym(M::MM, io::Coder, key::UInt64, N::Int, x::Int)::Int
    c = get!(() -> Int64[], M.fk, key)
    length(c) < N && append!(c, zeros(Int64, N - length(c)))
    fr = Int64[2 * c[i] + 1 for i in 1:N]
    x = freqp(io, fr, x)
    length(c) < x + 1 && append!(c, zeros(Int64, x + 1 - length(c)))
    c[x+1] += 1
    return x
end

@inline bk(x::Integer) = min(blen(x), 12)

# =====================================================================================================
# Timestamp models (distinct timestamps, coded up front): T0 = gap coder; DP / DFP = timemodels.T
# =====================================================================================================
const A_nF = sa("nF"); const A_t0 = sa("t0"); const A_gap = sa("gap"); const A_mf = sa("mf"); const A_sec = sa("sec")

function times_T0(io::Coder, tl::Vector{Int64})
    M = MM(); enc = io.enc
    nF = muint(M, io, A_nF, enc ? Int64(length(tl)) : 0)
    out = Int64[]; prev = Int64(0); pg = Int64(0)
    for i in 0:nF-1
        x = enc ? tl[i+1] - prev : 0
        g = i > 0 ? muint(M, io, (A_gap, bk(pg)), x) : muint(M, io, A_t0, x)
        prev += g; pg = i > 0 ? g : 0; push!(out, prev)
    end
    out
end

function times_T(io::Coder, tl::Vector{Int64}, F::Bool)   # opt 'DP' (F=false) or 'DFP' (F=true)
    M = MM(); enc = io.enc
    nF = muint(M, io, A_nF, enc ? Int64(length(tl)) : 0)
    mf = nbit(io, Int(F))
    out = Int64[]; prev = Int64(0); pg = Int64(0); ppg = Int64(0); hist = 0
    for i in 0:nF-1
        if i == 0
            t = muint(M, io, A_t0, enc ? tl[1] : 0); prev = t; push!(out, t); continue
        end
        b = bk(pg); p3 = bk(ppg) ÷ 3
        if mf == 1
            f = mbit(M, io, A_mf, (hist & 7,), enc ? Int(tl[i+1] % 60 == 0) : 0)
            hist = ((hist << 1) | f) & 7
            dm = muint2(M, io, (A_gap, b, f), (A_gap, b, p3, f), enc ? fld(tl[i+1], 60) - fld(prev, 60) : 0)
            m = fld(prev, 60) + dm
            if f == 1
                s = Int64(0)
            else
                lo = dm == 0 ? mod(prev, 60) + 1 : Int64(1)
                key = fm(hrest(hm(hm(SEEDC, 1), A_sec), (Int(dm == 0),), 1))
                s = lo + msym(M, io, key, Int(60 - lo), enc ? Int(mod(tl[i+1], 60) - lo) : 0)
            end
            t = m * 60 + s
        else
            t = prev + muint2(M, io, (A_gap, b), (A_gap, b, p3), enc ? tl[i+1] - prev : 0)
        end
        ppg = pg; pg = t - prev; prev = t; push!(out, t)
    end
    out
end

tcode(io::Coder, mode::Int, tl) = mode == 0 ? times_T0(io, tl) : mode == 3 ? times_X(io, tl) : times_T(io, tl, mode == 2)
time_costs(tl) = fetch.([Threads.@spawn((c = Coder(IDEAL); tcode(c, o, tl); c.cost)) for o in 0:3])

include("temporal_times.jl")
include("temporal_structs.jl")
include("temporal_dict.jl")
include("temporal_people.jl")
include("temporal_e20.jl")
include("temporal_sender.jl")
include("temporal_triangles.jl")
include("temporal_snapshot.jl")
include("temporal_format.jl")
include("temporal_fast.jl")
using .Fast

end # module
