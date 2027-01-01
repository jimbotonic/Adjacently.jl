# =====================================================================================================
# Fast search files. Nothing is learned while reading: the encoder counts first, stores fixed frequency
# tables, and codes small blocks with one rANS stream each. A look-up decodes one or a few blocks, which
# takes microseconds. The file is larger than the adaptive coders' file. Decoding uses integers only.
#
#   kind 1  events grouped by sender, then time        contacts of one sender in one block
#   kind 2  the same with the two people columns swapped (grouped by recipient)
#   kind 3  events in time order                       events of a moment in one or two blocks
#   kind 4  kind 3 plus, for each sender, the list of blocks that hold its events
#
# file: "TF" version kind | bit section (header, ids, curve, popular ids, tables, index) | 16-bit words of all streams
# =====================================================================================================
module Fast
export FastFile, encode_fast, person_events, person_events!, window_events, window_events!, isfast
const Ev = NTuple{3,Int64}
const PB = 12; const M = UInt32(1) << PB; const LOW = UInt32(1) << 16
const NS = 16 + 4 * 59                                            # classes: 0..15 as they are, then 4 per power of two
const VERSION_BYTE = 0x01
@inline function cls(x::Int64)
    x < 16 && return Int(x), 0
    e = 63 - leading_zeros(x); 16 + (e - 4) * 4 + Int((x >> (e - 2)) & 3), e - 2
end
@inline nbits(c::Int) = c < 16 ? 0 : (c - 16) >> 2 + 2
@inline base(c::Int) = c < 16 ? Int64(c) : Int64(4 + (c - 16) & 3) << nbits(c)
@inline zz(d::Int64) = d >= 0 ? 2d : -2d - 1
@inline uz(z::Int64) = iseven(z) ? z >> 1 : -((z + 1) >> 1)
# ---------- bit section: plain bits and Elias gamma numbers
mutable struct BitW; b::Vector{UInt8}; n::Int; end
BitW() = BitW(UInt8[], 0)
function bits!(w::BitW, x::Integer, k::Int)
    for i in k-1:-1:0; w.n & 7 == 0 && push!(w.b, 0x00); (x >> i) & 1 == 1 && (w.b[end] |= 0x80 >> (w.n & 7)); w.n += 1; end
end
gam!(w::BitW, x::Integer) = (y = Int64(x) + 1; k = 64 - leading_zeros(y); bits!(w, 0, k - 1); bits!(w, y, k))
mutable struct BitR; b::Vector{UInt8}; n::Int; end
function bits(r::BitR, k::Int)
    x = Int64(0); for _ in 1:k; x = 2x | ((r.b[r.n>>3+1] >> (7 - r.n & 7)) & 1); r.n += 1; end; x
end
function gam(r::BitR)
    k = 0; while bits(r, 1) == 0; k += 1; k > 62 && throw(ArgumentError("damaged file")); end
    (Int64(1) << k | bits(r, k)) - 1
end
incr!(w, v) = (p = Int64(0); gam!(w, length(v)); for x in v; gam!(w, Int64(x) - p); p = Int64(x); end)
incr(r, ::Type{T}) where {T} = (n = gam(r); p = Int64(0); v = T[]; for _ in 1:n; p += gam(r); push!(v, T(p)); end; v)
# ---------- frequency tables, 12 bits
struct Tabs; freq::Matrix{UInt16}; cum::Matrix{UInt16}; slot::Matrix{UInt8}; end
function Tabs(F::Matrix{UInt16})
    C = zeros(UInt16, size(F)); L = zeros(UInt8, Int(M), size(F, 2))
    for t in axes(F, 2); a = 0; for c in 1:NS; C[c, t] = a; for j in 1:F[c, t]; L[a+j, t] = c - 1; end; a += F[c, t]; end; end
    Tabs(F, C, L)
end
grid(f) = f < 8 ? f : (s = (64 - leading_zeros(Int64(f))) - 3; ((f + (1 << s >> 1)) >> s) << s)       # 3 significant bits, so a table is cheap to store
function count_tables(bl, nt)
    cnt = zeros(Int64, NS, nt); for S in bl, s in S; cnt[s.c+1, s.t] += 1; end; F = zeros(UInt16, NS, nt)
    for t in 1:nt
        n = sum(@view cnt[:, t]); n == 0 && continue; top = argmax(@view cnt[:, t])
        f = [c == 0 ? 0 : max(1, grid(c * Int(M) ÷ n)) for c in @view cnt[:, t]]; f[top] = 0
        while sum(f) >= Int(M); i = argmax(f); f[i] = grid(max(1, f[i] * 3 ÷ 4)); end
        f[top] = Int(M) - sum(f); F[:, t] .= f
    end
    Tabs(F)
end
function put_tables!(w, T::Tabs)                                  # one class is left out and takes what remains; only that one may lie off the grid
    for t in axes(T.freq, 2)
        f = Int.(T.freq[:, t]); if sum(f) == 0; bits!(w, 0, 1); continue; end
        bits!(w, 1, 1); top = something(findfirst(x -> x != grid(x), f), argmax(f)); gam!(w, top - 1); k = count(>(0), f) - 1; gam!(w, k); p = 0
        for c in 1:NS
            (f[c] == 0 || c == top) && continue; gam!(w, c - p - 1); p = c; x = f[c]; e = 63 - leading_zeros(Int64(x)); bits!(w, e, 4); e <= 2 ? bits!(w, x - (1 << e), e) : bits!(w, (x >> (e - 2)) & 3, 2)
        end
    end
end
function get_tables(r, nt)
    F = zeros(UInt16, NS, nt)
    for t in 1:nt
        bits(r, 1) == 0 && continue; top = gam(r) + 1; k = gam(r); p = 0; s = 0
        for _ in 1:k; p += gam(r) + 1; e = Int(bits(r, 4)); x = e <= 2 ? (1 << e) + bits(r, e) : (4 + bits(r, 2)) << (e - 2); F[p, t] = x; s += x; end
        s < Int(M) || throw(ArgumentError("damaged file")); F[top, t] = Int(M) - s
    end
    Tabs(F)
end
prices(T::Tabs) = [f == 0 ? 14.0 : PB - log2(f) for f in T.freq]
# ---------- rANS: 32-bit state, 16-bit words
struct Step; t::Int32; c::Int32; k::Int32; r::Int64; end          # table, class, number of plain bits, plain bits
@inline num!(S, t, x::Int64) = ((c, k) = cls(x); push!(S, Step(t, c, k, x & ((Int64(1) << k) - 1))); nothing)
@inline sym!(S, t, c) = (push!(S, Step(t, c, 0, 0)); nothing)
function rans!(w::Vector{UInt16}, S, T::Tabs)
    a = length(w) + 1; x = LOW
    for i in length(S):-1:1
        s = S[i]; k = Int(s.k); r = s.r
        while k > 0; j = min(k, 12); p = UInt32(r & ((1 << j) - 1)); r >>= j; k -= j; x >= (UInt64(1) << (32 - j)) && (push!(w, x % UInt16); x >>= 16); x = (x << j) | p; end
        f = UInt32(T.freq[s.c+1, s.t]); x >= (UInt64(f) << (32 - PB)) && (push!(w, x % UInt16); x >>= 16); x = ((x ÷ f) << PB) + x % f + T.cum[s.c+1, s.t]
    end
    push!(w, x % UInt16); push!(w, (x >> 16) % UInt16); reverse!(w, a); w
end
mutable struct Dec; x::UInt32; i::Int; end
Dec(w::Vector{UInt16}, o::Int) = Dec((UInt32(w[o+1]) << 16) | w[o+2], o + 3)
@inline function sym(d::Dec, w, T::Tabs, t::Int)
    x = d.x; s = x & (M - 1)
    @inbounds c = Int(T.slot[s+1, t]); @inbounds x = UInt32(T.freq[c+1, t]) * (x >> PB) + s - T.cum[c+1, t]
    x < LOW && (x = (x << 16) | w[d.i]; d.i += 1); d.x = x; c
end
@inline function num(d::Dec, w, T::Tabs, t::Int)
    c = sym(d, w, T, t); c < 16 && return Int64(c); k = nbits(c); r = Int64(0); j = (k - 1) % 12 + 1
    while k > 0
        x = d.x; r = (r << j) | (x & ((UInt32(1) << j) - 1)); x >>= j; x < LOW && (x = (x << 16) | w[d.i]; d.i += 1); d.x = x; k -= j; j = 12
    end
    base(c) + r
end
# ---------- largest id seen so far, as a broken line over time; tells where new ids are expected
@inline function curve(kt, kv, t::Int64)
    i = searchsortedlast(kt, t); i < 1 && return kv[1]; i >= length(kt) && return kv[end]
    a = kt[i]; b = kt[i+1]; kv[i] + (b > a ? Int64(div(Int128(kv[i+1] - kv[i]) * (t - a), b - a)) : 0)
end
@inline function icurve(kt, kv, v::Int64)
    i = searchsortedlast(kv, v); i < 1 && return kt[1]; i >= length(kv) && return kt[end]
    a = kv[i]; b = kv[i+1]; kt[i] + (b > a ? Int64(div(Int128(kt[i+1] - kt[i]) * (v - a), b - a)) : 0)
end
# ---------- people met recently, last first, with the place of their last use
const CAP = 1024
mutable struct Recent; v::Vector{Int32}; p::Vector{Int32}; n::Int; seq::Vector{Int32}; m::Int; end
Recent() = Recent(zeros(Int32, CAP), zeros(Int32, CAP), 0, zeros(Int32, 1024), 0)
@inline rfind(R::Recent, v::Int32) = (@inbounds for i in 1:R.n; R.v[i] == v && return i; end; 0)
@inline function touch!(R::Recent, v::Int32, r::Int)              # v moves to the front; returns who followed its last use, or -1
    R.m += 1; R.m > length(R.seq) && resize!(R.seq, 2length(R.seq)); g = Int32(-1)
    @inbounds begin
        R.seq[R.m] = v
        if r > 0; g = R.seq[R.p[r]+1]; else r = R.n < CAP ? (R.n += 1) : CAP; end
        for i in r:-1:2; R.v[i] = R.v[i-1]; R.p[i] = R.p[i-1]; end
        R.v[1] = v; R.p[1] = R.m
    end
    g
end
struct FastFile
    kind::Int; n::Int; np::Int; t0::Int64; B::Int; fine::Int; ids::Vector{Int64}; kt::Vector{Int64}; kv::Vector{Int64}; popu::Vector{Int32}; popv::Vector{Int32}; T::Tabs
    w::Vector{UInt16}; first::Vector{Int64}; off::Vector{Int64}     # first person (kinds 1, 2) or first time (3, 4) of each block
    ls::Vector{Int32}; lv::Vector{Int32}                           # shared contact lists (kinds 3, 4)
    IT::Tabs; iw::Vector{UInt16}; ifirst::Vector{Int64}; ioff::Vector{Int64}; bytes::Int
end
Base.show(io::IO, F::FastFile) = print(io, "FastFile(", F.n, " events, ", ("by sender", "by recipient", "by time", "by time + sender index")[F.kind], ", ", F.bytes, " bytes)")
@inline gclass(g::Int64) = g == 0 ? 0 : min(1 + (63 - leading_zeros(g)) >> 1, 15)
@inline dclass(n::Int) = n < 4 ? 0 : n < 32 ? 1 : n < 256 ? 2 : 3
# ---------- kinds 1 and 2. Tables: 1 people skipped | 2 events of a person | 3 people in the block | 4 first time | 5:68 gap | 69:100 mode | 101:108 rank | 109:110 popular | 111:116 near
const NP = 116
# modes: 0 who followed last time | 1 recent contact | 2 popular id | 3 near own id | 4 near the last new id | 5 near the id expected at that time
function enc_person!(S, u::Int, E, lo, hi, kt, kv, prank, cost, fine, R)
    n = hi - lo + 1; R.n = 0; R.m = 0; dc = fine * dclass(n); last = Int64(u); g = Int32(-1); pm = 0; pg = Int64(1); t = Int64(0)
    for i in lo:hi
        v, ti = E[i]
        if i == lo; num!(S, 4, zz(ti - icurve(kt, kv, Int64(u)))); d = Int64(1)
        else d = ti - t; num!(S, 5 + dc * 16 + gclass(pg), d); d > 0 && (pg = d); end
        t = ti; z = d == 0 ? 1 : 0; mc = 69 + z * 16 + fine * pm * 2 + (g >= 0 ? 1 : 0); r = rfind(R, v); best = Inf; mode = 0; x = Int64(0); T = 0
        pr(TT, xx) = (c = cls(xx); cost === nothing ? 2.0 + c[2] + min(c[1], 16) / 4 : cost[c[1]+1, TT] + c[2])
        try1(md, TT, xx) = (w = (cost === nothing ? (md == 0 ? 0.5 : 2.0) : cost[md+1, mc]) + (md == 0 ? 0.0 : pr(TT, xx)); if w < best; best = w; mode = md; x = xx; T = TT; end)
        g == v && try1(0, 0, Int64(0)); r > 0 && try1(1, 101 + dc * 2 + z, Int64(r - 1)); prank[v+1] > 0 && try1(2, 109 + z, Int64(prank[v+1] - 1))
        try1(3, 111 + z, zz(v - Int64(u))); try1(4, 113 + z, zz(v - last)); try1(5, 115 + z, zz(v - curve(kt, kv, ti)))
        sym!(S, mc, mode); mode > 0 && num!(S, T, x); mode >= 2 && (last = Int64(v)); pm = mode; g = touch!(R, v, r)
    end
end
function enc_people(E, st, kt, kv, prank, cost, fine, B)
    out = Vector{Step}[]; first = Int64[]; S = Step[]; R = Recent(); ne = 0; nx = 0; k = 0
    fin() = (isempty(S) || (c = Step[]; num!(c, 3, Int64(k - 1)); push!(out, append!(c, S))))
    for u in 0:length(st)-2
        n = st[u+2] - st[u+1]; n == 0 && continue
        if ne >= B || isempty(first) || (ne > 0 && ne + n > 4B); fin(); S = Step[]; push!(first, u); ne = 0; nx = u; k = 0; end
        num!(S, 1, Int64(u - nx)); num!(S, 2, Int64(n - 1)); nx = u + 1; k += 1; enc_person!(S, u, E, st[u+1], st[u+2] - 1, kt, kv, prank, cost, fine, R); ne += n
    end
    fin(); out, first
end
@inline orig(F, u) = isempty(F.ids) ? Int64(u) : F.ids[u+1]
@inline function dec_person!(out, d::Dec, F::FastFile, u::Int, n::Int, R::Recent, keep::Bool, from::Int64, to::Int64)
    w = F.w; T = F.T; R.n = 0; R.m = 0; dc = F.fine * dclass(n); last = Int64(u); g = Int32(-1); pm = 0; pg = Int64(1); t = Int64(0)
    for i in 1:n
        if i == 1; t = icurve(F.kt, F.kv, Int64(u)) + uz(num(d, w, T, 4)); e = Int64(1)
        else e = num(d, w, T, 5 + dc * 16 + gclass(pg)); t += e; e > 0 && (pg = e); end
        z = e == 0 ? 1 : 0; mode = sym(d, w, T, 69 + z * 16 + F.fine * pm * 2 + (g >= 0 ? 1 : 0)); r = -1
        v = mode == 0 ? g : mode == 1 ? (r = Int(num(d, w, T, 101 + dc * 2 + z)) + 1; R.v[r]) : mode == 2 ? F.popv[num(d, w, T, 109 + z)+1] :
            mode == 3 ? Int32(u + uz(num(d, w, T, 111 + z))) : mode == 4 ? Int32(last + uz(num(d, w, T, 113 + z))) : Int32(curve(F.kt, F.kv, t) + uz(num(d, w, T, 115 + z)))
        mode >= 2 && (last = Int64(v)); pm = mode
        keep && from <= t <= to && push!(out, F.kind == 1 ? (t + F.t0, orig(F, u), orig(F, v)) : (t + F.t0, orig(F, v), orig(F, u)))
        n > 1 && (g = touch!(R, v, r >= 0 ? r : rfind(R, v)))
    end
end
# one block of people; u >= 0 keeps only that person
function dec_people!(out, F::FastFile, b::Int, u::Int, R::Recent, from=typemin(Int64), to=typemax(Int64))
    d = Dec(F.w, Int(F.off[b])); p = Int(F.first[b]); k = Int(num(d, F.w, F.T, 3)) + 1
    for _ in 1:k
        p += Int(num(d, F.w, F.T, 1)); u >= 0 && p > u && return; n = Int(num(d, F.w, F.T, 2)) + 1
        dec_person!(out, d, F, p, n, R, u < 0 || p == u, from, to); p == u && return; p += 1
    end
end
# ---------- kinds 3 and 4. Tables: 1:16 gap | 17:32 sender mode | 33:34 recent | 35:36 popular | 37:40 near | 41:104 contact mode | 105:112 place in list | 113:114 recent | 115:116 popular | 117:122 near | 125:130 lists
const NT = 130
@inline lcl(n) = n < 2 ? 0 : n < 4 ? 1 : n < 8 ? 2 : n < 16 ? 3 : n < 32 ? 4 : n < 64 ? 5 : n < 256 ? 6 : 7
function enc_block(E, r, ls, lv, pu, pv, kt, kv, cost)
    S = Step[]; R = Recent(); t = E[r[1]][1]; u0 = Int64(0); v0 = Int64(0); pg = Int64(1); um = 0; vm = 0
    pr(T, x) = (c = cls(x); cost === nothing ? 2.0 + c[2] + min(c[1], 16) / 4 : cost[c[1]+1, T] + c[2])
    for (q, i) in enumerate(r)
        ti, u, v = E[i]; d = ti - t; q > 1 && (num!(S, 1 + gclass(pg), d); d > 0 && (pg = d)); t = ti; z = d == 0 && q > 1 ? 1 : 0; cu = curve(kt, kv, ti)
        T0 = 17 + z * 8 + um; best = Inf; md = 0; T = 0; x = Int64(0)
        try1(m, TT, xx) = (w = (cost === nothing ? 2.0 : cost[m+1, T0]) + (TT == 0 ? 0.0 : pr(TT, xx)); if w < best; best = w; md = m; T = TT; x = Int64(xx); end)
        q > 1 && u == u0 && try1(0, 0, 0); q > 1 && u == v0 && try1(1, 0, 0); a = rfind(R, Int32(u)); a > 0 && try1(2, 33 + z, a - 1); pu[u+1] > 0 && try1(3, 35 + z, Int64(pu[u+1] - 1))
        try1(4, 37 + z, zz(u - cu)); try1(5, 39 + z, zz(u - u0)); sym!(S, T0, md); md > 1 && num!(S, T, x); um = md
        same = q > 1 && u == u0; lo = ls[u+1]; n = ls[u+2] - lo; T0 = 41 + (same ? 1 : 0) + 2z + 4 * (n > 0 ? 1 : 0) + 8 * vm; best = Inf
        q > 1 && v == v0 && try1(0, 0, 0); j = n > 0 ? searchsortedfirst(view(lv, lo:lo+n-1), v) : 1; inl = n > 0 && j <= n && lv[lo+j-1] == v
        inl && try1(1, 105 + lcl(n), j - 1); b = rfind(R, Int32(v)); b > 0 && try1(2, 113 + z, b - 1); pv[v+1] > 0 && try1(3, 115 + z, Int64(pv[v+1] - 1))
        try1(4, 117 + z, zz(v - cu)); try1(5, 119 + z, zz(v - u)); try1(6, 121 + z, zz(v - v0)); same && inl && searchsortedfirst(view(lv, lo:lo+n-1), v0 + 1) == j && try1(7, 0, 0)
        sym!(S, T0, md); 1 <= md <= 6 && num!(S, T, x); vm = md; touch!(R, Int32(u), a); touch!(R, Int32(v), rfind(R, Int32(v))); u0 = u; v0 = v
    end
    S
end
function dec_block!(out, F::FastFile, b::Int, R::Recent, from::Int64, to::Int64, only::Int=-1)
    w = F.w; T = F.T; d = Dec(w, Int(F.off[b])); R.n = 0; R.m = 0; t = F.first[b]; u0 = Int32(0); v0 = Int32(0); pg = Int64(1); um = 0; vm = 0
    for q in 1:(b < length(F.first) ? F.B : F.n - (b - 1) * F.B)
        e = q > 1 ? num(d, w, T, 1 + gclass(pg)) : Int64(1); q > 1 && (t += e; e > 0 && (pg = e)); t > to && return; z = e == 0 ? 1 : 0; cu = curve(F.kt, F.kv, t)
        md = sym(d, w, T, 17 + z * 8 + um); a = -1
        u = md == 0 ? u0 : md == 1 ? v0 : md == 2 ? (a = Int(num(d, w, T, 33 + z)) + 1; R.v[a]) : md == 3 ? F.popu[num(d, w, T, 35 + z)+1] : md == 4 ? Int32(cu + uz(num(d, w, T, 37 + z))) : Int32(u0 + uz(num(d, w, T, 39 + z)))
        um = md; same = q > 1 && u == u0; lo = Int(F.ls[u+1]); n = Int(F.ls[u+2]) - lo
        md = sym(d, w, T, 41 + (same ? 1 : 0) + 2z + 4 * (n > 0 ? 1 : 0) + 8 * vm)
        v = md == 0 ? v0 : md == 1 ? F.lv[lo+num(d, w, T, 105 + lcl(n))] : md == 2 ? R.v[num(d, w, T, 113 + z)+1] : md == 3 ? F.popv[num(d, w, T, 115 + z)+1] :
            md == 4 ? Int32(cu + uz(num(d, w, T, 117 + z))) : md == 5 ? Int32(u + uz(num(d, w, T, 119 + z))) : md == 6 ? Int32(v0 + uz(num(d, w, T, 121 + z))) : F.lv[lo+searchsortedfirst(view(F.lv, lo:lo+n-1), v0 + Int32(1))-1]
        vm = md; touch!(R, u, a >= 0 ? a : rfind(R, u)); touch!(R, v, rfind(R, v)); u0 = u; v0 = v
        t >= from && (only < 0 || u == only) && push!(out, (t + F.t0, orig(F, u), orig(F, v)))
    end
end
# ---------- sender index of kind 4. Tables: 1 people skipped | 2 blocks of a person | 3 people in the group | 4 first block | 5:12 steps between blocks
icl(n) = n < 3 ? 0 : n < 5 ? 1 : n < 9 ? 2 : n < 17 ? 3 : n < 65 ? 4 : n < 257 ? 5 : n < 1025 ? 6 : 7
guess(first, kt, kv, u) = Int64(searchsortedlast(first, icurve(kt, kv, Int64(u))))
function enc_index(E, B, np, first, kt, kv)
    L = [Int32[] for _ in 1:np]; for i in eachindex(E); b = (i - 1) ÷ B + 1; l = L[E[i][2]+1]; (isempty(l) || l[end] != b) && push!(l, b); end
    bl = Vector{Step}[]; fi = Int64[]; S = Step[]; n = 0; k = 0; nx = 0; fin() = (isempty(S) || (c = Step[]; num!(c, 3, Int64(k - 1)); push!(bl, append!(c, S))))
    for u in 0:np-1
        l = L[u+1]; isempty(l) && continue
        if n >= 64 || isempty(fi) || (n > 0 && n + length(l) > 256); fin(); S = Step[]; push!(fi, u); n = 0; k = 0; nx = u; end
        num!(S, 1, Int64(u - nx)); num!(S, 2, Int64(length(l) - 1)); nx = u + 1; k += 1; n += length(l); num!(S, 4, zz(l[1] - guess(first, kt, kv, u)))
        for j in 2:length(l); num!(S, 5 + icl(length(l)), Int64(l[j] - l[j-1] - 1)); end
    end
    fin(); bl, fi
end
function blocks_of(F::FastFile, u::Int)
    ids = Int[]; g = searchsortedlast(F.ifirst, u); g < 1 && return ids; w = F.iw; T = F.IT; d = Dec(w, Int(F.ioff[g])); p = Int(F.ifirst[g])
    for _ in 1:Int(num(d, w, T, 3))+1
        p += Int(num(d, w, T, 1)); p > u && return ids; n = Int(num(d, w, T, 2)) + 1; b = uz(num(d, w, T, 4)); c = 5 + icl(n); hit = p == u
        hit && (b += guess(F.first, F.kt, F.kv, u); push!(ids, b)); for _ in 2:n; b += num(d, w, T, c) + 1; hit && push!(ids, b); end
        hit && return ids; p += 1
    end
    ids
end
# ---------- writing
top_ids(c, least) = (p = Int32.(filter(v -> c[v+1] >= least, 0:length(c)-1)); sort!(p, by=v -> (-c[v+1], v)); r = zeros(Int32, length(c)); for (i, v) in enumerate(p); r[v+1] = i; end; (p, r))
"""
    encode_fast(events; by=:sender, block_events=32) -> bytes

A file for fast look-ups. `by=:sender` or `:recipient` groups the events by that person, `:time` keeps them in time
order, `:both` keeps time order and adds an index of senders.
"""
function encode_fast(events; by::Symbol=:sender, block_events::Int=32)
    kind = by === :sender ? 1 : by === :recipient ? 2 : by === :time ? 3 : by === :both ? 4 : throw(ArgumentError("by must be :sender, :recipient, :time or :both"))
    1 <= block_events <= 100_000 || throw(ArgumentError("block_events must be between 1 and 100000")); B = block_events; n = length(events)
    w = BitW(); gam!(w, n); head = UInt8['T', 'F', VERSION_BYTE, kind]; n == 0 && return [head; w.b]
    E = Ev[kind == 2 ? (e[1], e[3], e[2]) : (e[1], e[2], e[3]) for e in events]; sort!(E); t0 = E[1][1]
    minimum(e -> min(e[1], e[2], e[3]), E) >= 0 || throw(ArgumentError("times and ids must not be negative")); E[end][1] - t0 < Int64(1) << 60 || throw(ArgumentError("the times span too wide a range"))
    mx = maximum(e -> max(e[2], e[3]), E); ids = sort!(unique!([[e[2] for e in E]; [e[3] for e in E]])); dense = mx < 8 * length(ids) && mx < 1 << 30
    at = Dict{Int64,Int64}(); if !dense; for (i, x) in enumerate(ids); at[x] = i - 1; end; end
    E = dense ? Ev[(e[1] - t0, e[2], e[3]) for e in E] : Ev[(e[1] - t0, at[e[2]], at[e[3]]) for e in E]; np = Int(dense ? mx + 1 : length(ids)); np < 1 << 31 || throw(ArgumentError("too many people"))
    gam!(w, np); gam!(w, t0); gam!(w, B); bits!(w, dense ? 0 : 1, 1); dense || incr!(w, ids)
    kt = Int64[]; kv = Int64[]; m = Int64(0); every = max(1, n ÷ min(512, 1 + n ÷ 256)); for (i, e) in enumerate(E); m = max(m, e[2], e[3]); (i % every == 0 || i == 1) && (push!(kt, e[1]); push!(kv, m)); end
    incr!(w, kt); incr!(w, kv); idb = 64 - leading_zeros(Int64(np)); putpop(p) = (gam!(w, length(p)); for v in p; bits!(w, v, idb); end); words = UInt16[]; off = Int64[]
    if kind <= 2
        st = zeros(Int, np + 1); for e in E; st[e[2]+2] += 1; end; st[1] = 1; for i in 2:np+1; st[i] += st[i-1]; end
        P = Vector{Tuple{Int32,Int64}}(undef, n); q = copy(st); for e in E; P[q[e[2]+1]] = (Int32(e[3]), e[1]); q[e[2]+1] += 1; end
        uses = zeros(Int, np); seen = Set{Int64}(); for e in E; k = e[2] * np + e[3]; k in seen || (push!(seen, k); uses[e[3]+1] += 1); end; pop, prank = top_ids(uses, 6)
        best = nothing
        for fine in (n < 300_000 ? (1, 0) : (1,))                    # short files: also try fewer tables
            cost = nothing; local bl, first, T; for _ in 1:4; bl, first = enc_people(P, st, kt, kv, prank, cost, fine, B); T = count_tables(bl, NP); cost = prices(T); end
            tw = BitW(); put_tables!(tw, T); ws = UInt16[]; of = Int64[]; for S in bl; push!(of, length(ws)); rans!(ws, S, T); end
            size = tw.n + 16 * length(ws); (best === nothing || size < best[1]) && (best = (size, fine, T, ws, of, first))
        end
        _, fine, T, words, off, first = best; bits!(w, fine, 1); putpop(pop); put_tables!(w, T); incr!(w, first); incr!(w, off)
    else
        rs = [i:min(n, i + B - 1) for i in 1:B:n]; first = Int64[E[r[1]][1] for r in rs]; lastb = Dict{Int64,Int}(); uses = Dict{Int64,Int}()
        for (b, r) in enumerate(rs), i in r; k = E[i][2] * np + E[i][3]; get(lastb, k, 0) == b || (uses[k] = get(uses, k, 0) + 1; lastb[k] = b); end
        ks = sort!([k for (k, c) in uses if c >= 2]); ls = zeros(Int32, np + 1); for k in ks; ls[k÷np+2] += 1; end; ls[1] = 1; for i in 2:np+1; ls[i] += ls[i-1]; end; lv = Int32[k % np for k in ks]
        cu = zeros(Int, np); cv = zeros(Int, np); for e in E; cu[e[2]+1] += 1; end; for (k, c) in uses; c < 2 && (cv[k%np+1] += c); end; popu, pu = top_ids(cu, 6); popv, pv = top_ids(cv, 6)
        L = Step[]; sk = 0                                           # the shared lists: people skipped, length, then sorted contacts
        for u in 0:np-1; m = ls[u+2] - ls[u+1]; m == 0 && (sk += 1; continue); num!(L, 125, Int64(sk)); sk = 0; num!(L, 126, Int64(m - 1)); p = Int64(-1)
            for j in ls[u+1]:ls[u+2]-1; v = Int64(lv[j]); p < 0 ? num!(L, 127, zz(v - u)) : num!(L, 128 + min(2, lcl(m) ÷ 3), v - p - 1); p = v; end; end
        cost = nothing; local bl, T; for _ in 1:4; bl = [enc_block(E, r, ls, lv, pu, pv, kt, kv, cost) for r in rs]; T = count_tables([bl; [L]], NT); cost = prices(T); end
        for S in bl; push!(off, length(words)); rans!(words, S, T); end; lo = length(words); rans!(words, L, T)
        putpop(popu); putpop(popv); put_tables!(w, T); incr!(w, first); incr!(w, off); gam!(w, lo); gam!(w, count(u -> ls[u+2] > ls[u+1], 0:np-1)); gam!(w, length(words))
        if kind == 4
            ib, fi = enc_index(E, B, np, first, kt, kv); IT = count_tables(ib, 12); io = Int64[]; iw = UInt16[]; for S in ib; push!(io, length(iw)); rans!(iw, S, IT); end
            put_tables!(w, IT); incr!(w, fi); incr!(w, io); append!(words, iw)
        end
    end
    out = [head; w.b]; for x in words; push!(out, x % UInt8); push!(out, (x >> 8) % UInt8); end; out
end
# ---------- opening
isfast(b::Vector{UInt8}) = length(b) >= 5 && b[1] == UInt8('T') && b[2] == UInt8('F')
"    FastFile(bytes)   opens a file written by `encode_fast`; the small tables and indexes are unpacked once"
function FastFile(b::Vector{UInt8})
    isfast(b) || throw(ArgumentError("not a fast-search file")); b[3] == VERSION_BYTE || throw(ArgumentError("fast-search format version $(b[3]) is not supported")); kind = Int(b[4]); 1 <= kind <= 4 || throw(ArgumentError("damaged file"))
    r = BitR(b, 32); n = Int(gam(r)); E0 = Tabs(zeros(UInt16, NS, 1)); I64 = Int64[]; I32 = Int32[]; W = UInt16[]
    n == 0 && return FastFile(kind, 0, 0, 0, 1, 0, I64, I64, I64, I32, I32, E0, W, I64, I64, I32, I32, E0, W, I64, I64, length(b))
    np = Int(gam(r)); t0 = gam(r); B = Int(gam(r)); ids = bits(r, 1) == 1 ? incr(r, Int64) : I64; kt = incr(r, Int64); kv = incr(r, Int64); idb = 64 - leading_zeros(Int64(np)); getpop() = Int32[bits(r, idb) for _ in 1:gam(r)]
    fine = 0; popu = I32; ls = I32; lv = I32; IT = E0; iw = W; fi = I64; io = I64
    if kind <= 2
        fine = Int(bits(r, 1)); popv = getpop(); T = get_tables(r, NP); first = incr(r, Int64); off = incr(r, Int64)
    else
        popu = getpop(); popv = getpop(); T = get_tables(r, NT); first = incr(r, Int64); off = incr(r, Int64); lo = Int(gam(r)); nl = Int(gam(r)); nw = Int(gam(r))
        if kind == 4; IT = get_tables(r, 12); fi = incr(r, Int64); io = incr(r, Int64); end
    end
    o = (r.n + 7) ÷ 8; iseven(length(b) - o) || throw(ArgumentError("damaged file")); w = UInt16[UInt16(b[i]) | UInt16(b[i+1]) << 8 for i in o+1:2:length(b)]
    if kind >= 3
        iw = w[nw+1:end]; resize!(w, nw); ls = zeros(Int32, np + 1); lv = Int32[]; u = 0; ls[1] = 1; nl > 0 && (d = Dec(w, lo))
        for _ in 1:nl
            k = Int(num(d, w, T, 125)); for _ in 1:k; u += 1; ls[u+1] = length(lv) + 1; end; m = Int(num(d, w, T, 126)) + 1; p = Int64(-1)
            for _ in 1:m; p = p < 0 ? u + uz(num(d, w, T, 127)) : p + num(d, w, T, 128 + min(2, lcl(m) ÷ 3)) + 1; 0 <= p < np || throw(ArgumentError("damaged file")); push!(lv, p); end; u += 1; ls[u+1] = length(lv) + 1
        end
        while u < np; u += 1; ls[u+1] = length(lv) + 1; end
    end
    FastFile(kind, n, np, t0, B, fine, ids, kt, kv, popu, popv, T, w, first, off, ls, lv, IT, iw, fi, io, length(b))
end
# ---------- reading
short(F, u::Integer) = isempty(F.ids) ? (0 <= u < F.np ? Int(u) : -1) : (i = searchsortedfirst(F.ids, Int64(u)); i <= length(F.ids) && F.ids[i] == u ? i - 1 : -1)
"""
    person_events(f, person) -> events      (time, sender, recipient), in time order

Every event of one sender, or of one recipient when the file is grouped by recipient. Fast on files written with
`by=:sender`, `:recipient` or `:both`; a `:time` file is read in full. `person_events!(out, f, person, scratch)` reuses memory.
"""
person_events(F::FastFile, u::Integer) = person_events!(Ev[], F, u, Recent())
function person_events!(out, F::FastFile, u::Integer, R::Recent)
    empty!(out); p = F.n == 0 ? -1 : short(F, u); p < 0 && return out
    if F.kind <= 2; b = searchsortedlast(F.first, p); b >= 1 && dec_people!(out, F, b, p, R)
    elseif F.kind == 4; for b in blocks_of(F, p); dec_block!(out, F, b, R, typemin(Int64), typemax(Int64), p); end
    else for b in eachindex(F.first); dec_block!(out, F, b, R, typemin(Int64), typemax(Int64), p); end; end
    out
end
"""
    window_events(f, from, to) -> events    with from <= time <= to, sorted

Fast on files written with `by=:time` or `:both`; the other kinds are read in full.
"""
window_events(F::FastFile, from::Integer, to::Integer) = window_events!(Ev[], F, Int64(from), Int64(to), Recent())
function window_events!(out, F::FastFile, from::Int64, to::Int64, R::Recent)
    empty!(out); (F.n == 0 || to < from || to < F.t0) && return out; a = max(from, F.t0) - F.t0; z = to - F.t0
    if F.kind <= 2; for b in eachindex(F.first); dec_people!(out, F, b, -1, R, a, z); end; sort!(out)
    else b = max(1, searchsortedfirst(F.first, a) - 1); while b <= length(F.first) && F.first[b] <= z; dec_block!(out, F, b, R, a, z); b += 1; end; isempty(F.ids) || issorted(out) || sort!(out); end
    out
end
all_events(F::FastFile) = window_events(F, 0, typemax(Int64))
end
