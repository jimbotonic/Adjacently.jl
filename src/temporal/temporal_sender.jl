# The sender-first coder. The pair coder (temporal_e20.jl) predicts who talks to whom as a pair; this one codes the
# senders of a timestamp in id order and then the recipients given their sender. It suits streams where many senders
# share a timestamp (daily records), and streams where recipients follow each other in typical sequences (course items).
#
# Senders and recipients seen before are drawn from a candidate list with a softmax over log-count features and
# learned hit rates; when a timestamp has many senders, every known sender gets an active/inactive bit instead.

const A_sns = sa("sf_ns"); const A_snn = sa("sf_nn"); const A_ssw = sa("sf_sw"); const A_snsd = sa("sf_nsd"); const A_ssn = sa("sf_sn")
const A_slc = sa("sf_lc"); const A_sgs = sa("sf_gs"); const A_sgc = sa("sf_gc"); const A_snS = sa("sf_nS"); const A_snR = sa("sf_nR"); const A_ssi = sa("sf_si"); const A_ssr = sa("sf_sr"); const A_snr = sa("sf_nr")
const A_srn = sa("sf_rn"); const A_sri = sa("sf_ri"); const A_srr = sa("sf_rr"); const A_smu = sa("sf_mu")
const A_srg = sa("sf_rg"); const SF_BIG = 12
const A_sgn = sa("sf_s"); const A_pos = sa("sf_p"); const A_neg = sa("sf_n")

const SF_LR = 0.03; const SF_EPS = 0.05; const SF_DENSE = 32
const SF_NB = 21                    # features every candidate has; the remaining ones come from the count tables
const SF_NH = 11; const SF_EV = 4; const SF_ED = 24; const SF_HZ = 1 << 16
const SF_H1 = log(2.0) / 32; const SF_H2 = log(2.0) / 512; const SF_H3 = log(2.0) / 16384
# fast logarithm and exponential (errors about 1e-4); plain arithmetic, so the decoder gets the same values
@inline function sf_ln(x::Float32)
    i = reinterpret(Int32, x); m = reinterpret(Float32, (i & 0x007fffff) | 0x3f800000)
    y = -1.7417939f0 + (2.8212026f0 + (-1.4699568f0 + (0.44717955f0 - 0.056570851f0 * m) * m) * m) * m
    (Float32((i >> 23) - Int32(127)) + y) * 0.6931472f0
end
@inline sf_ln1(x::Integer) = sf_ln(Float32(x) + 1.0f0)
@inline sf_lc(c::Integer) = sf_ln(Float32(c) + 0.5f0)
@inline function sf_exp(x::Float32)                                          # -80 <= x <= 0
    k = unsafe_trunc(Int32, x * 1.442695f0 - 0.5f0); f = x - Float32(k) * 0.6931472f0
    y = 1.0f0 + f * (1.0f0 + f * (0.5f0 + f * (0.16666667f0 + f * (0.041666667f0 + f * 0.0083333333f0))))
    reinterpret(Float32, (k + Int32(127)) << 23) * y
end
@inline sf_tb(x) = (L = blen(x); L < 2 ? L : 2L - 2 + Int((x >> (L - 2)) & 1))      # half-octave bucket
@inline sf_hz(a, b) = Int32((((a * 1009 + b) * 40503) >> 3) & (SF_HZ - 1) + 1)

# starting weights of the features, for senders and for recipients: medians of what a dozen files ended with
const SF_WS = [-0.09, 0.01, 0.23, 0.24, -0.06, -0.02, 0.07, 0.07, -0.08, 0.0, 0.18, 0.12, 0.1, 0.16, 0.02, 0.08, 0.0, 0.0, 0.0, 0.0, 0.0, 0.06, -0.03, 0.01, 0.01, -0.02, 0.0, 0.01, 0.0, 0.0, 0.0]
const SF_WR = [-0.08, 0.01, 0.25, 0.24, -0.01, -0.04, 0.01, -0.05, -0.02, -0.02, 0.2, 0.18, 0.03, 0.03, -0.0, 0.05, 0.0, 0.0, 0.0, 0.0, 0.0, 0.04, -0.1, -0.05, 0.05, 0.01, 0.05, -0.0, 0.04, -0.0, -0.03, -0.0, 0.01, -0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]

# what is kept per item and role
struct Rec
    lastt::Int64; last::Int32; cnt::Int32; ld1::Float32; ld2::Float32; ld3::Float32; lc::Float32; day::Int32; dayn::Int32     # ld: log decayed counts, lc: log count
end
struct Rate                                 # one context of the learned hit rates: log rate, exposures, exposures at which to refresh, hits
    l::Float32; e::Float32; next::Float32; h::Float32
end
# Softmax over candidate items (dense indices 1, 2, ...)
mutable struct Soft
    nf::Int; np::Int; w0::Vector{Float64}
    rec::Vector{Rec}; clock::Int; nxt::Vector{Int32}; prv::Vector{Int32}; head::Int                # items by last use
    X::Matrix{Float32}; z::Vector{Float32}; p::Vector{Float64}; q::Vector{Float32}; g::Vector{Float32}
    W::Dict{Tuple{Int,Int},Vector{Float64}}; sets::Vector{Vector{Float64}}                        # weights, then summed squared gradients
    ord::Vector{Int}; cand::Vector{Int}; at::Vector{UInt64}; gen::Int             # at: generation and slot of a candidate
    HI::Matrix{Int32}; hr::Vector{Vector{Rate}}
end
Soft(w0::Vector{Float64}, np::Int) = (nf = length(w0); Soft(nf, np, w0, Rec[], 0, Int32[], Int32[], 0,
    zeros(Float32, nf, 1024), zeros(Float32, 1024), zeros(1024), zeros(Float32, 1024), zeros(Float32, nf), Dict{Tuple{Int,Int},Vector{Float64}}(), Vector{Float64}[], Int[], Int[], UInt64[], 0,
    ones(Int32, SF_NH, 1024), [fill(Rate(log(0.01) + 5, 50, 52, 0.5), SF_HZ) for _ in 1:SF_NH]))
@inline sf_slot(S::Soft, c::Integer) = @inbounds Int(S.at[c] & 0xffffffff)
sf_cnt(S::Soft, c::Int) = @inbounds Int(S.rec[c].cnt)

sf_add!(S::Soft) = (push!(S.rec, Rec(0, 0, 0, -30, -30, -30, sf_lc(0), 0, 0)); push!(S.at, 0); push!(S.nxt, 0); push!(S.prv, -1))
function sf_use!(S::Soft, c::Int, t::Int64, d::Int)
    if S.head != c
        if S.prv[c] != -1
            a = S.prv[c]; b = S.nxt[c]; S.nxt[a] = b; b != 0 && (S.prv[b] = a)
        end
        S.nxt[c] = S.head; S.head != 0 && (S.prv[S.head] = c); S.prv[c] = 0; S.head = c
    end
    S.clock += 1; x = S.rec[c]; a = S.clock - x.last
    S.rec[c] = Rec(t, S.clock, x.cnt + 1, log(exp(x.ld1 - a * SF_H1) + 1), log(exp(x.ld2 - a * SF_H2) + 1), log(exp(x.ld3 - a * SF_H3) + 1),
                   sf_lc(x.cnt + 1), d, x.day == d ? x.dayn + 1 : 1)
end
sf_begin!(S::Soft) = (S.gen = (S.gen + 1) & 0xffffffff; empty!(S.cand))
@inline function sf_cand!(S::Soft, c::Integer)
    @inbounds if S.at[c] >> 32 != S.gen
        push!(S.cand, Int(c)); S.at[c] = UInt64(S.gen) << 32 | length(S.cand)
    end
    nothing
end
@inline sf_in(S::Soft, c::Integer) = c > 0 && @inbounds(S.at[c] >> 32) == S.gen

# admissible items: id above the previous one coded
struct OkItem
    v::Vector{Int64}; lo::Int64; ex::Int          # ex: an item already ruled out
end
OkItem(v::Vector{Int64}, lo::Int64) = OkItem(v, lo, 0)
@inline (o::OkItem)(c) = @inbounds o.v[c] > o.lo && c != o.ex

function sf_recents!(S::Soft, ok::OkItem)
    c = S.head; w = 0
    @inbounds while c != 0 && w < S.np
        ok(c) && sf_cand!(S, c)
        c = Int(S.nxt[c]); w += 1
    end
end
function sf_base!(S::Soft, t::Int64, d::Int)
    n = length(S.cand)
    if size(S.X, 2) < n
        S.X = zeros(Float32, S.nf, 2n); S.HI = ones(Int32, SF_NH, 2n); S.z = zeros(Float32, 2n); S.p = zeros(2n); S.q = zeros(Float32, 2n)
    end
    X = S.X; clk = S.clock + 1; h1 = Float32(SF_H1); h2 = Float32(SF_H2); h3 = Float32(SF_H3); rec = S.rec; cand = S.cand
    @inbounds for j in 1:n
        x = rec[cand[j]]; a = clk - x.last; la = sf_lc(a); fa = Float32(a)
        X[1, j] = x.lc; X[2, j] = max(x.ld1 - fa * h1, -8.0f0); X[3, j] = max(x.ld2 - fa * h2, -8.0f0)
        X[4, j] = max(x.ld3 - fa * h3, -8.0f0); X[5, j] = la; X[6, j] = Float32(a == 1); X[7, j] = la * la * 0.125f0
        X[8, j] = Float32(x.cnt == 1); X[9, j] = sf_ln1(t - x.lastt) * 0.5f0
        X[10, j] = x.day == d ? sf_lc(x.dayn) + 0.7f0 : 0.0f0
        for f in SF_NB+1:S.nf
            X[f, j] = 0.0f0
        end
    end
    n
end
# features 11..21: learned log hit rates of the candidate's contexts S.HI
function sf_rates!(S::Soft, n::Int)
    HI = S.HI; X = S.X
    for h in 1:SF_NH
        hr = S.hr[h]
        @inbounds for j in 1:n
            X[10+h, j] = hr[HI[h, j]].l
        end
    end
end
# The two sums below decide how a file is read, so the order of the additions is part of the format: it is written out here and
# must not be left to the compiler, which would choose it by the vector width of the processor. Blocks of 32 (or 16) running sums with fused
# multiply-add, the blocks added up in a fixed order, then the rest one by one.
const V8 = NTuple{8,Float32}
@inline dot8(w, X, i::Int, k::Int, A::V8) = @inbounds (fma(w[i+1], X[k+1], A[1]), fma(w[i+2], X[k+2], A[2]), fma(w[i+3], X[k+3], A[3]), fma(w[i+4], X[k+4], A[4]),
    fma(w[i+5], X[k+5], A[5]), fma(w[i+6], X[k+6], A[6]), fma(w[i+7], X[k+7], A[7]), fma(w[i+8], X[k+8], A[8]))
@inline add4(A, B, C, D) = ((B + A) + C) + D
function sf_dot(w::Vector{Float32}, X::Matrix{Float32}, j::Int, nf::Int)
    a = 0.0f0; i = 0; o = (j - 1) * size(X, 1)
    if nf >= 32
        A = B = C = D = (0.0f0, 0.0f0, 0.0f0, 0.0f0, 0.0f0, 0.0f0, 0.0f0, 0.0f0)
        while i + 32 <= nf
            A = dot8(w, X, i, o + i, A); B = dot8(w, X, i + 8, o + i + 8, B); C = dot8(w, X, i + 16, o + i + 16, C); D = dot8(w, X, i + 24, o + i + 24, D); i += 32
        end
        h = map(add4, A, B, C, D); a = ((h[1] + h[5]) + (h[3] + h[7])) + ((h[2] + h[6]) + (h[4] + h[8]))
    end
    @inbounds while i < nf; i += 1; a = fma(w[i], X[o+i], a); end
    a
end
@inline odds4(p, a::Float64, i::Int) = @inbounds (x1 = a * p[i+1]; x2 = a * p[i+2]; x3 = a * p[i+3]; x4 = a * p[i+4]; (x1 / (1 + x1), x2 / (1 + x2), x3 / (1 + x3), x4 / (1 + x4)))
@inline fsq(q::Float64, g::Float64) = fma(q, 1 - q, g)
function sf_odds(p::Vector{Float64}, a::Float64, n::Int)                    # sums of q and of q (1 - q), q = a p / (1 + a p)
    f = 0.0; g = 0.0; i = 0
    if n >= 16
        F1 = F2 = F3 = F4 = G1 = G2 = G3 = G4 = (0.0, 0.0, 0.0, 0.0)
        while i + 16 <= n
            q = odds4(p, a, i); F1 = map(+, F1, q); G1 = map(fsq, q, G1); q = odds4(p, a, i + 4); F2 = map(+, F2, q); G2 = map(fsq, q, G2)
            q = odds4(p, a, i + 8); F3 = map(+, F3, q); G3 = map(fsq, q, G3); q = odds4(p, a, i + 12); F4 = map(+, F4, q); G4 = map(fsq, q, G4); i += 16
        end
        h = map(add4, F1, F2, F3, F4); f = (h[1] + h[3]) + (h[2] + h[4]); h = map(add4, G1, G2, G3, G4); g = (h[1] + h[3]) + (h[2] + h[4])
    end
    @inbounds while i < n; i += 1; x = a * p[i]; q = x / (1 + x); f += q; g = fsq(q, g); end
    f, g
end
function sf_probs!(S::Soft, n::Int, ctxs)
    empty!(S.sets); nf = S.nf
    for (i, c) in enumerate(ctxs)
        w = get(S.W, c, nothing)
        if w === nothing
            w = zeros(2nf)
            i == 1 && copyto!(w, S.w0)
            S.W[c] = w
        end
        push!(S.sets, w)
    end
    w = S.g; fill!(w, 0.0f0)
    for s in S.sets
        @inbounds for f in 1:nf
            w[f] += Float32(s[f])
        end
    end
    X = S.X; z = S.z; p = S.p; q = S.q; m = -Inf32
    @inbounds for j in 1:n
        a = sf_dot(w, X, j, nf); z[j] = a; m = max(m, a)
    end
    @inbounds @simd for j in 1:n
        q[j] = sf_exp(max(z[j] - m, -40.0f0))
    end
    s = 0.0
    @inbounds for j in 1:n; s += q[j]; end
    a = 0.9999 / s; b = 0.0001 / n
    @inbounds @simd for j in 1:n
        p[j] = a * q[j] + b
    end
end
function sf_learn!(S::Soft, n::Int, pos::Int, set::Bool)
    HI = S.HI; X = S.X; g = S.g; p = S.p; nf = S.nf; z = S.z
    for h in 1:SF_NH
        hr = S.hr[h]
        @inbounds for j in 1:n
            set && z[j] < 0 && continue             # not judged
            i = HI[h, j]; x = hr[i]; e = x.e + 1.0f0
            if e < x.next
                hr[i] = Rate(x.l, e, x.next, x.h)
            else                                    # refresh the stored log rate when the exposure has grown by 3%
                y = x.h
                e > 60000 && (e /= 2; y /= 2)
                hr[i] = Rate(sf_ln(y / e + 1.0f-6) + 5.0f0, e, e * 1.03f0 + 1, y)
            end
        end
        i = HI[h, pos]; x = hr[i]; hr[i] = Rate(sf_ln((x.h + 1) / x.e + 1.0f-6) + 5.0f0, x.e, x.next, x.h + 1)
    end
    fill!(g, 0.0f0)
    @inbounds for j in 1:n
        q = Float32(p[j]); abs(q) < 1.0f-6 && continue
        @simd for f in 1:nf
            g[f] -= q * X[f, j]
        end
    end
    @inbounds for f in 1:nf
        g[f] += X[f, pos]
    end
    for (is, s) in enumerate(S.sets)
        big = false; @inbounds for f in 1:nf; big |= abs(s[f]) > 0.5; end; pl = big ? 0.003 : 0.0
        @inbounds for f in 1:nf
            y = Float64(g[f]); s[nf+f] += y * y; s[f] += SF_LR * y / sqrt(s[nf+f] + 1.0) - pl * (s[f] - (is == 1 ? S.w0[f] : 0.0))
        end
    end
end
# Several items of a set are coded in id order. Each candidate has its own chance of being in the set, odds proportional
# to its softmax weight and scaled so that the chances add up to the `m` items still to come; the next item is the first
# candidate, in id order, that is in the set. Leaves the chances in S.z and the distribution of the next item in S.p.
const SF_NEAR = 16
function sf_order!(S::Soft, n::Int, m::Float64, val::Vector{Int64})
    p = S.p; z = S.z; o = S.ord; resize!(o, n); goal = min(m, 0.95 * n); l = log(goal)
    for i in 1:n; o[i] = i; end
    sort!(o, by=j -> @inbounds(val[S.cand[j]]))
    for _ in 1:8
        f, g = sf_odds(p, exp(l), n)
        d = clamp((goal - f) / (g + 1e-9), -2.0, 2.0); l += d
        abs(d) < 1e-3 && break
    end
    a = exp(l); c = 1.0; s = 0.0
    @inbounds for j in o
        x = a * p[j]; q = x / (1 + x); z[j] = q; p[j] = c * q; s += p[j]; c *= 1 - q
    end
    @inbounds for j in 1:n
        p[j] = 0.9999 * p[j] / s + 0.0001 / n
    end
end
# code one candidate: the item c when encoding; returns the item
function sf_pick!(S::Soft, io::Coder, n::Int, ctxs, c::Int, m::Int, val::Vector{Int64}, new::Float64)
    sf_rates!(S, n); sf_probs!(S, n, ctxs); m > 1 && sf_order!(S, n, 1 + (m - 1) * (1 - new), val)
    pos = catp(io, S.p, n, io.enc ? sf_slot(S, c) - 1 : 0) + 1
    if m > 1       # gradient: what was passed over counts against; as the chances always add up to m, it is centred over all candidates
        x = val[S.cand[pos]]; a = 1.0; b = 1e-9
        @inbounds for j in 1:n
            q = S.z[j]; b += q * (1 - q); val[S.cand[j]] <= x && (a -= q)
        end
        @inbounds for j in 1:n
            q = S.z[j]; i = val[S.cand[j]] <= x; S.p[j] = (i ? q : 0.0) + a * q * (1 - q) / b; i || (S.z[j] = -1.0)
        end
    end
    sf_learn!(S, n, pos, m > 1)
    return S.cand[pos]
end

# Count tables: context -> items with counts, most recently used first (linked lists in shared arrays)
mutable struct CTab
    ix::Dict{Int64,Int32}; head::Vector{Int32}; tot::Vector{Int32}; len::Vector{Int32}
    item::Vector{Int32}; ct::Vector{Int32}; nxt::Vector{Int32}; cap::Int
end
CTab(cap::Int) = CTab(Dict{Int64,Int32}(), Int32[], Int32[], Int32[], Int32[], Int32[], Int32[], cap)
@inline ct_ctx(T::CTab, k::Int64) = Int(get(T.ix, k, Int32(0)))
function ct_bump!(T::CTab, key::Int64, c::Int)
    k = get(T.ix, key, Int32(0))
    if k == 0
        push!(T.head, 0); push!(T.tot, 0); push!(T.len, 0); k = Int32(length(T.head)); T.ix[key] = k
    end
    @inbounds begin
        pv = Int32(0); q = T.head[k]; pp = Int32(0)
        while q != 0 && T.item[q] != c
            pp = pv; pv = q; q = T.nxt[q]
        end
        if q == 0
            if T.len[k] >= T.cap                # reuse the least recently used entry
                q = pv; T.tot[k] -= T.ct[q]; T.ct[q] = 0; T.item[q] = c
                pp != 0 ? (T.nxt[pp] = 0) : (T.head[k] = 0)
            else
                push!(T.item, c); push!(T.ct, 0); push!(T.nxt, 0); q = Int32(length(T.item)); T.len[k] += 1
            end
            T.nxt[q] = T.head[k]; T.head[k] = q
        elseif pv != 0
            T.nxt[pv] = T.nxt[q]; T.nxt[q] = T.head[k]; T.head[k] = q
        end
        T.ct[q] += 1; T.tot[k] += 1
    end
    nothing
end
function ct_cands!(S::Soft, T::CTab, k::Int, ok::OkItem, K::Int)
    k == 0 && return
    q = T.head[k]; r = 0
    @inbounds while q != 0 && r < K
        c = Int(T.item[q]); ok(c) && sf_cand!(S, c)
        q = T.nxt[q]; r += 1
    end
end
# features f (log share in the context), f+1 (present) and, with own=true, f+2 (1 / position); returns the context total
function ct_feats!(S::Soft, T::CTab, k::Int, f::Int; own::Bool=false)
    k == 0 && return 0
    N = Int(T.tot[k]); X = S.X; b = log(SF_EPS / (N + SF_EPS))
    @inbounds for j in 1:length(S.cand)
        X[f, j] = b
    end
    q = T.head[k]; r = 0
    @inbounds while q != 0
        c = Int(T.item[q])
        if sf_in(S, c)
            s = sf_slot(S, c); X[f, s] = sf_ln((T.ct[q] + 0.05f0) / (N + 0.05f0)); X[f+1, s] = 1.0
            own && (X[f+2, s] = 1 / (1 + r)); r += 1
        end
        q = T.nxt[q]
    end
    N
end

function sf_newid!(M::MM, io::Coder, tag::Int64, last::Int64, v::Int64)      # an id not seen before in this role
    d = v - last; enc = io.enc
    mbit(M, io, (tag, A_sgn), (), enc ? Int(d > 0) : 0) == 1 ? last + 1 + muint(M, io, (tag, A_pos), enc ? d - 1 : Int64(0)) :
                                                              last - muint(M, io, (tag, A_neg), enc ? -d : Int64(0))
end

# New ids: two predictors, the one that was cheaper lately is used and the other one learns alongside.
# 1. distance from the last new id (ids handed out in sequence); 2. any unseen id between the smallest and the largest
# id so far is equally likely, given that ids are sorted and about 1 + e new ones are still to come.
mutable struct SeenIds               # sorted ids in chunks, with the number of ids before each chunk
    ch::Vector{Vector{Int64}}; before::Vector{Int}
end
function si_rank(S::SeenIds, x::Int64)            # ids <= x
    c = searchsortedlast(S.ch, x, by=y -> y isa Int64 ? y : @inbounds(y[1]))
    c == 0 ? 0 : S.before[c] + searchsortedlast(S.ch[c], x)
end
function si_select(S::SeenIds, k::Int)             # the k-th smallest id
    c = searchsortedlast(S.before, k - 1); S.ch[c][k-S.before[c]]
end
function si_add!(S::SeenIds, x::Int64)
    if isempty(S.ch)
        push!(S.ch, [x]); push!(S.before, 0); return
    end
    c = max(1, searchsortedlast(S.ch, x, by=y -> y isa Int64 ? y : @inbounds(y[1]))); v = S.ch[c]
    insert!(v, searchsortedfirst(v, x), x)
    @inbounds @simd for i in c+1:length(S.before)
        S.before[i] += 1
    end
    if length(v) > 4096
        insert!(S.ch, c + 1, v[2049:end]); resize!(v, 2048); insert!(S.before, c + 1, S.before[c] + 2048)
    end
    nothing
end
function si_del!(S::SeenIds, x::Int64)
    c = max(1, searchsortedlast(S.ch, x, by=y -> y isa Int64 ? y : @inbounds(y[1]))); v = S.ch[c]
    deleteat!(v, searchsortedfirst(v, x))
    @inbounds @simd for i in c+1:length(S.before)
        S.before[i] -= 1
    end
    isempty(v) && (deleteat!(S.ch, c); deleteat!(S.before, c))
    nothing
end
# the ids nearest to x: calls f on up to k ids at or below x and k above
function si_near(f::F, S::SeenIds, x::Int64, k::Int) where {F}
    isempty(S.ch) && return
    c = max(1, searchsortedlast(S.ch, x, by=y -> y isa Int64 ? y : @inbounds(y[1]))); i = searchsortedlast(S.ch[c], x)
    a = c; j = i
    for _ in 1:k
        while j < 1
            a -= 1; a < 1 && break
            j = length(S.ch[a])
        end
        a < 1 && break
        f(S.ch[a][j]); j -= 1
    end
    a = c; j = i + 1
    for _ in 1:k
        if j > length(S.ch[a])
            a += 1; a > length(S.ch) && break
            j = 1
        end
        f(S.ch[a][j]); j += 1
    end
end
const A_nia = sa("sf_nia"); const A_niu = sa("sf_niu")
# Binary tree over the id range: at every node, the chance that the id lies in the upper half starts from the share of
# unseen ids there and is corrected by how recent new ids, and recent ids of any kind, split at that node.
mutable struct IdNode
    a::Float64; b::Float64; n::Int; c::Float64; m::Int        # new ids: fast and slow share of the upper half, visits; all ids: share, visits
end
const NI_IN = 3
struct IdTree
    nodes::Dict{Int64,IdNode}; W::Array{Float64,3}
end
IdTree() = IdTree(Dict{Int64,IdNode}(), (w = zeros(2, NI_IN, 24 * 8); w[1, :, :] .= 0.25; w))
@inline id_key(h::Int, v::Int64) = (Int64(h) << 40) | (v >> h)
@inline nd!(T::IdTree, h::Int, v::Int64) = get!(() -> IdNode(0.5, 0.5, 0, 0.5, 0), T.nodes, id_key(h, v))
# Ids near ids used lately. The place of an id in a sorted set (unseen ids, or known ones) is a mixture over a few anchors: the last
# ids used in this role, those this sender used last, others the caller names. Around an anchor, the distance in places has learned
# shares for 1, 2-3, 4-7, ... on either side; how often each anchor is the right one is learned as well.
const NR_K = 16; const NR_Q = 8; const NR_O = 4; const NR_A = NR_K + NR_Q + NR_O; const NR_B = 42; const NR_CAP = 4000.0
mutable struct Near
    w::Vector{Float64}; h::Array{Float64,3}                       # weight of each anchor (last: no anchor, any place); shares by distance class, side, kind
    n::Int; pos::Vector{Int}; ix::Vector{Int}; m::Vector{Float64}; r::Vector{Float64}       # anchors now: number, place, which; scratch
end
Near() = Near(ones(NR_A + 1), ones(NR_B, 2, 3), 0, zeros(Int, NR_A), zeros(Int, NR_A), zeros(NR_A + 1), zeros(NR_A + 1))
@inline nr_kind(i::Int) = i <= NR_K ? 1 : i <= NR_K + NR_Q ? 2 : 3
# share of the distances 1..d on one side
@inline function nr_cum(h::Array{Float64,3}, d::Int, side::Int, kind::Int)
    d <= 0 && return 0.0
    b = blen(d); s = 0.0
    @inbounds for i in 1:b-1; s += h[i, side, kind]; end
    f = 1 << (b - 1)
    @inbounds s + h[b, side, kind] * ((d - f + 1) / f)
end
# share of the places a+1..b for the anchor at place p: places after p are 1, 2, ... up, place p and those before it 1, 2, ... down
@inline nr_mass(h, p::Int, a::Int, b::Int, k::Int) =
    (b > p ? nr_cum(h, b - p, 1, k) - nr_cum(h, max(a, p) - p, 1, k) : 0.0) + (a < p ? nr_cum(h, p - a, 2, k) - nr_cum(h, p - min(b, p), 2, k) : 0.0)
function nr_total!(R::Near, m::Vector{Float64}, a::Int, b::Int)
    s = 0.0
    @inbounds for j in 1:R.n
        i = R.ix[j]; x = R.w[i] * nr_mass(R.h, R.pos[j], a, b, nr_kind(i)); m[j] = x; s += x
    end
    @inbounds m[R.n+1] = R.w[NR_A+1] * (b - a)
    s
end
# v: a place in 1..n above lo; m of them are expected in order (e more after this one). Anchors must be set.
function nr_code!(R::Near, io::Coder, lo::Int, n::Int, e::Float64, v::Int)
    a = lo; b = n; e1 = 1 + e; u = R.w[NR_A+1] / n
    q = nr_total!(R, R.m, a, b) + u * (b - a)
    while b - a > 1
        c = (a + b) >> 1; up = nr_total!(R, R.r, c, b) + u * (b - c)
        pr = clamp(up / q, 1e-6, 1 - 1e-6); pt = e1 == 1 ? pr : clamp(pr^e1, 1e-6, 1 - 1e-6)
        if bitp(io, pt, io.enc ? Int(v > c) : 0) == 1
            a = c; q = up
        else
            b = c; q = max(q - up, 1e-12); e1 = max(1.0, e1 * (1 - pr) / (1 - pt))
        end
    end
    return b
end
function nr_learn!(R::Near, n::Int, v::Int)
    s = nr_total!(R, R.m, v - 1, v); u = R.w[NR_A+1] / n; s += u; w = R.w; h = R.h
    @inbounds for j in 1:R.n
        g = R.m[j] / s; i = R.ix[j]; p = R.pos[j]; w[i] += g; h[v > p ? blen(v - p) : blen(p - v + 1), v > p ? 1 : 2, nr_kind(i)] += g
    end
    w[NR_A+1] += u / s
    fixed_sum(w, 0, length(w)) > NR_CAP && (w .*= 0.5)
    for k in 1:3; x = @view h[:, :, k]; fixed_sum(h, (k - 1) * length(x), length(x)) > NR_CAP && (x .*= 0.5); end
end
mutable struct NewIds
    seen::SeenIds; lo::Int64; hi::Int64; last::Int64; M1::MM; M2::MM; c1::Float64; c2::Float64; rate::Float64; tag::Int64; T::IdTree
    below::SeenIds; above::SeenIds; M3::MM; c3::Float64; eh::Int; W0::Array{Float64,3}; W1::Array{Float64,3}; W2::Array{Float64,3}; W3::Array{Float64,3}; k1::Float64; k2::Float64
    lastu::Vector{Int64}; anc::Vector{Int64}; anx::Vector{Int}; R4::Near; M4::MM; c4::Float64; R5::Near; k3::Float64      # last ids used; anchors now
end
const NI_DEPTH = 13                                               # levels with statistics
NewIds(tag::Int64) = NewIds(SeenIds(Vector{Int64}[], Int[]), -1, -1, -1, MM(), MM(), 0.0, 0.0, 0.5, tag, IdTree(),
    SeenIds(Vector{Int64}[], Int[]), SeenIds(Vector{Int64}[], Int[]), MM(), 0.0, 0, IdTree().W, IdTree().W, IdTree().W, IdTree().W, 0.0, 0.0,
    Int64[], Int64[], Int[], Near(), MM(), 0.0, Near(), 0.0)
function ni_see!(N::NewIds, x::Int64)
    si_has(N.below, x) && si_del!(N.below, x); si_has(N.above, x) && si_del!(N.above, x)
    x > 0 && !si_has(N.seen, x - 1) && !si_has(N.below, x - 1) && si_add!(N.below, x - 1)
    si_has(N.seen, x + 1) || si_has(N.above, x + 1) || si_add!(N.above, x + 1)
    si_add!(N.seen, x); N.lo = N.lo < 0 ? x : min(N.lo, x); N.hi = max(N.hi, x)
end
function ni_anchors!(N::NewIds)                                    # the last ids used; the caller may add others with ni_anchor!
    empty!(N.anc); empty!(N.anx)
    for (i, x) in enumerate(N.lastu); push!(N.anc, x); push!(N.anx, i); end
end
ni_anchor!(N::NewIds, i::Int, x::Int64) = (push!(N.anc, x); push!(N.anx, i); nothing)
function ni_place!(N::NewIds, R::Near, new::Bool)                  # anchors as places among the unseen ids up to hi, or among the known ones
    hi = N.hi; R.n = length(N.anc); n = si_rank(N.seen, hi); t = Int(hi + 1) - n
    @inbounds for (j, x) in enumerate(N.anc)
        y = min(x, hi); r = si_rank(N.seen, y); R.pos[j] = new ? Int(y + 1) - r : r; R.ix[j] = N.anx[j]
    end
    new ? t : n
end
# fourth predictor of new ids: near an id used lately
function ni_nearby!(N::NewIds, io::Coder, lo::Int64, e::Float64, v::Int64)
    enc = io.enc; hi = N.hi; M = N.M4
    n = hi < 0 ? 0 : ni_place!(N, N.R4, true); a = hi < 0 ? 0 : lo < 0 ? 0 : lo >= hi ? n : Int(lo + 1) - si_rank(N.seen, lo)
    if n - a <= 0 || mbit(M, io, (A_nia, N.tag), (hi < 0,), enc ? Int(v > hi) : 0) == 1
        b = max(lo, hi); return b + 1 + muint(M, io, (A_niu, N.tag), enc ? v - b - 1 : Int64(0))
    end
    q = nr_code!(N.R4, io, a, n, e, enc ? Int(v + 1) - si_rank(N.seen, v) : 0)
    x0 = Int64(0); x1 = hi                                          # the q-th unseen id
    while x0 < x1
        y = (x0 + x1) >> 1; Int(y + 1) - si_rank(N.seen, y) >= q ? (x1 = y) : (x0 = y + 1)
    end
    nr_learn!(N.R4, n, q)
    return x0
end
# a known id above lo, near one used lately
function ni_known!(N::NewIds, io::Coder, lo::Int64, e::Float64, v::Int64)
    n = ni_place!(N, N.R5, false); a = lo < 0 ? 0 : si_rank(N.seen, lo); a < n || throw(ArgumentError("damaged stream"))
    q = nr_code!(N.R5, io, a, n, e, io.enc ? si_rank(N.seen, v) : 0); nr_learn!(N.R5, n, q)
    return si_select(N.seen, q)
end
function ni_use!(N::NewIds, x::Int64)                              # any use of an id
    q = findfirst(==(x), N.lastu); q === nothing ? (length(N.lastu) >= NR_K && pop!(N.lastu)) : deleteat!(N.lastu, q); pushfirst!(N.lastu, x)
    L = blen(N.hi)
    for h in L:-1:max(1, L - NI_DEPTH + 1)
        o = nd!(N.T, h, x); b = Float64((x >> (h - 1)) & 1); o.m += 1; o.c += (b - o.c) / min(o.m + 1.5, 200.0)
    end
end
unseen(N::NewIds, a::Int64, b::Int64) = b <= a ? 0 : Int(b - a) - (si_rank(N.seen, b) - si_rank(N.seen, a))      # unseen ids in (a, b]
function ni_spread!(N::NewIds, io::Coder, lo::Int64, e::Float64, v::Int64, M::MM=N.M2, W::Array{Float64,3}=N.T.W)
    enc = io.enc; hi = N.hi; n = unseen(N, lo, hi)
    if n == 0 || mbit(M, io, (A_nia, N.tag), (hi < 0,), enc ? Int(v > hi) : 0) == 1
        b = max(lo, hi); return b + 1 + muint(M, io, (A_niu, N.tag), enc ? v - b - 1 : Int64(0))
    end
    L = blen(hi); x = Int64(0); e1 = 1 + e      # x: start of the current range of 2^h ids
    for h in L:-1:1
        mid = x + (Int64(1) << (h - 1)); stop = min(hi, x + (Int64(1) << h) - 1)
        nu = mid > hi ? 0 : unseen(N, max(lo, mid - 1), stop)
        if nu == 0; continue; end
        if nu == n; x = mid; continue; end
        q = nu / n; sq = log(q / (1 - q)); d = L - h; z = sq; bit = enc ? Int(v >= mid) : 0
        if d < NI_DEPTH
            o = nd!(N.T, h, x); k = min(d, 23) * 8 + min(blen(o.n), 7) + 1
            f1 = o.n / (o.n + 1.0); f2 = o.m / (o.m + 4.0)
            g1 = f1 * (log(o.a / (1 - o.a)) - sq); g2 = f1 * (log(o.b / (1 - o.b)) - sq); g3 = f2 * (log(o.c / (1 - o.c)) - sq)
            z += W[1, 1, k] * g1 + W[1, 2, k] * g2 + W[1, 3, k] * g3
        end
        pr = clamp(1 / (1 + exp(-z)), 1e-5, 1 - 1e-5); pt = clamp(pr^e1, 1e-6, 1 - 1e-6)
        bit = bitp(io, pt, bit)
        if d < NI_DEPTH
            g = bit == 1 ? e1 * (1 - pr) : -e1 * pt * (1 - pr) / (1 - pt)
            @inbounds for (i, gi) in enumerate((g1, g2, g3))
                y = g * gi; W[2, i, k] += y * y; W[1, i, k] += 0.05 * y / sqrt(W[2, i, k] + 1)
            end
        end
        bit == 1 ? (x = mid; n = nu) : (n -= nu; e1 = max(1.0, e1 * (1 - pr) / (1 - pt)))      # so many of those to come are expected in the lower half
    end
    enc || (n = unseen(N, max(lo, x - 1), x)) == 1 || throw(ArgumentError("damaged stream"))
    return x
end
# the same walk over a sorted set of ids (known people; ids next to one already seen): v is one of the ids above lo in S
si_count(S::SeenIds, a::Int64, b::Int64) = b <= a ? 0 : si_rank(S, b) - si_rank(S, a)
function ni_among!(N::NewIds, io::Coder, S::SeenIds, W::Array{Float64,3}, lo::Int64, e::Float64, v::Int64)
    enc = io.enc; hi = N.hi + 1; n = si_count(S, lo, hi); n > 0 || throw(ArgumentError("damaged stream"))
    L = blen(hi); L0 = blen(N.hi); x = Int64(0); e1 = 1 + e
    for h in L:-1:1
        n == 1 && return si_select(S, si_rank(S, max(lo, x - 1)) + 1)
        mid = x + (Int64(1) << (h - 1)); stop = min(hi, x + (Int64(1) << h) - 1)
        nu = mid > hi ? 0 : si_count(S, max(lo, mid - 1), stop)
        nu == 0 && continue
        if nu == n; x = mid; continue; end
        q = nu / n; sq = log(q / (1 - q)); d = L0 - h; z = sq; bit = enc ? Int(v >= mid) : 0; st = 0 <= d < NI_DEPTH; k = 1; g1 = g2 = g3 = 0.0
        if st
            o = nd!(N.T, h, x); k = min(d, 23) * 8 + min(blen(o.n), 7) + 1
            f1 = o.n / (o.n + 1.0); f2 = o.m / (o.m + 4.0)
            g1 = f1 * (log(o.a / (1 - o.a)) - sq); g2 = f1 * (log(o.b / (1 - o.b)) - sq); g3 = f2 * (log(o.c / (1 - o.c)) - sq)
            z += W[1, 1, k] * g1 + W[1, 2, k] * g2 + W[1, 3, k] * g3
        end
        pr = clamp(1 / (1 + exp(-z)), 1e-5, 1 - 1e-5); pt = clamp(pr^e1, 1e-6, 1 - 1e-6)
        bit = bitp(io, pt, bit)
        if st
            g = bit == 1 ? e1 * (1 - pr) : -e1 * pt * (1 - pr) / (1 - pt)
            @inbounds for (i, gi) in enumerate((g1, g2, g3))
                y = g * gi; W[2, i, k] += y * y; W[1, i, k] += 0.05 * y / sqrt(W[2, i, k] + 1)
            end
        end
        bit == 1 ? (x = mid; n = nu) : (n -= nu; e1 = max(1.0, e1 * (1 - pr) / (1 - pt)))      # so many of those to come are expected in the lower half
    end
    return si_select(S, si_rank(S, max(lo, x - 1)) + 1)
end
# third predictor: is the new id just below or just above an id already seen, and which of those places
const A_nif = sa("sf_nif")
si_has(S::SeenIds, x::Int64) = !isempty(S.ch) && si_rank(S, x) > si_rank(S, x - 1)
function ni_edge!(N::NewIds, io::Coder, lo::Int64, e::Float64, v::Int64)
    enc = io.enc; h = N.eh; M = N.M3; k = enc ? (si_has(N.below, v) ? 1 : si_has(N.above, v) ? 2 : 0) : 0
    a = mbit(M, io, (A_nif, N.tag, 0), (h & 15,), Int(k > 0))
    a == 1 && (k = 1 + mbit(M, io, (A_nif, N.tag, 1), (h & 15,), enc ? k - 1 : 0))
    a == 1 || (k = 0)
    N.eh = (h << 2 | k) & 255
    k == 0 && return ni_spread!(N, io, lo, e, v, M, N.W0)
    return ni_among!(N, io, k == 1 ? N.below : N.above, k == 1 ? N.W1 : N.W2, lo, e, v)
end
function ni_learn!(N::NewIds, x::Int64)                            # a new id, before it is marked as seen
    L = blen(N.hi)
    x <= N.hi && for h in L:-1:max(1, L - NI_DEPTH + 1)
        o = nd!(N.T, h, x); b = Float64((x >> (h - 1)) & 1); o.n += 1
        o.a = clamp(o.a + (b - o.a) / min(o.n + 1.5, 20.0), 1e-3, 1 - 1e-3); o.b = clamp(o.b + (b - o.b) / min(o.n + 1.5, 300.0), 1e-3, 1 - 1e-3)
    end
end
function ni_code!(N::NewIds, io::Coder, lo::Int64, m::Int, v::Int64)
    e = (m - 1) * N.rate; c = io.cost; w = argmin((N.c1, N.c2, N.c3, N.c4))
    x = w == 1 ? sf_newid!(N.M1, io, N.tag, N.last, v) : w == 2 ? ni_spread!(N, io, lo, e, v) : w == 3 ? ni_edge!(N, io, lo, e, v) : ni_nearby!(N, io, lo, e, v); y = io.cost - c
    x > lo || throw(ArgumentError("damaged stream"))
    a = b = f = z = y
    w == 1 || (sh = Coder(IDEAL); sf_newid!(N.M1, sh, N.tag, N.last, x); a = sh.cost)
    w == 2 || (sh = Coder(IDEAL); ni_spread!(N, sh, lo, e, x); b = sh.cost)
    w == 3 || (sh = Coder(IDEAL); ni_edge!(N, sh, lo, e, x); f = sh.cost)
    w == 4 || (sh = Coder(IDEAL); ni_nearby!(N, sh, lo, e, x); z = sh.cost)
    N.c3 = 0.95 * N.c3 + f; N.c4 = 0.95 * N.c4 + z
    N.c1 = 0.95 * N.c1 + a; N.c2 = 0.95 * N.c2 + b; N.last = x; ni_learn!(N, x)
    return x
end

function sf_sender_ctx!(S::Soft, n::Int, t::Int64, d::Int, lastr::Vector{Int}, sgap::Vector{Int64}, val::Vector{Int64}, pv::Int64, O::Union{Nothing,Soft})
    HI = S.HI
    @inbounds for j in 1:n
        c = S.cand[j]; x = S.rec[c]; e = sf_tb(t - x.lastt); a = sf_tb(S.clock + 1 - x.last); cb = min(blen(Int(x.cnt)), 7); sg = sf_tb(sgap[c])
        HI[1, j] = sf_hz(e, cb); HI[2, j] = sf_hz(lastr[c] % 4096 + 64, e >> 1); HI[3, j] = sf_hz(a, sg >> 1); HI[4, j] = sf_hz(e, sg)
        HI[5, j] = sf_hz(sf_dist(val[c], pv), 0); HI[6, j] = sf_hz(x.day == d ? min(sf_tb(Int(x.dayn)), 15) : 0, e)
        HI[7, j] = O === nothing ? Int32(1) : sf_hz(sf_tb(O.clock + 1 - O.rec[c].last), sf_tb(t - O.rec[c].lastt) * 2 + (e < 60)); HI[8, j] = Int32(1)
    end
end
# recent activity around an id: decayed counts in 2^SD_B bins (and in bins 8 times wider) over the id range
const SD_B = 11; const SD_H = log(2.0) / 1500
mutable struct Dens
    sh::Int; f::Vector{Float64}; w::Vector{Float64}; tot::Float64; amp::Float64      # counts are kept multiplied by a growing amplitude
end
Dens() = Dens(0, zeros(1 << SD_B), zeros(1 << (SD_B - 3)), 0.0, 1.0)
function sd_use!(D::Dens, x::Int64)
    while x >> D.sh >= 1 << SD_B
        for v in (D.f, D.w)
            k = length(v) ÷ 2
            for i in 1:k; v[i] = v[2i-1] + v[2i]; end
            v[k+1:end] .= 0.0
        end
        D.sh += 1
    end
    D.amp *= exp(SD_H); i = x >> D.sh; D.f[i+1] += D.amp; D.w[(i>>3)+1] += D.amp; D.tot += D.amp
    if D.amp > 1e20
        D.f ./= D.amp; D.w ./= D.amp; D.tot /= D.amp; D.amp = 1.0
    end
end
function sd_feats!(S::Soft, n::Int, f::Int, D::Dens, val::Vector{Int64})
    X = S.X; t = D.tot / D.amp + 1.0; a = Float32((1 << SD_B) / (t * D.amp)); a0 = Float32(0.05 * (1 << SD_B) / t); sh = D.sh
    b = a / 8; b0 = a0 / 8
    @inbounds for j in 1:n
        i = val[S.cand[j]] >> sh
        i >= 1 << SD_B && continue
        X[f, j] = sf_ln(Float32(D.f[i+1] * a) + a0) * 0.5f0; X[f+1, j] = sf_ln(Float32(D.w[(i>>3)+1] * b) + b0) * 0.5f0
    end
end
# signed distance between ids, in half octaves; 0: no reference
@inline sf_dist(a::Int64, b::Int64) = b < 0 ? 0 : a >= b ? 1 + 2 * sf_tb(a - b) : 2 + 2 * sf_tb(b - a)
function sf_nearest(o::Vector{Int64}, x::Int64)            # distance to the nearest id of a sorted list
    isempty(o) && return Int64(-1)
    i = searchsortedfirst(o, x); d = typemax(Int64)
    @inbounds i <= length(o) && (d = o[i] - x)
    @inbounds i > 1 && (d = min(d, x - o[i-1]))
    d
end
function ct_ids!(out::Vector{Int64}, T::CTab, k::Int, val::Vector{Int64})
    empty!(out); k == 0 && return out
    q = T.head[k]
    @inbounds while q != 0
        push!(out, val[T.item[q]]); q = T.nxt[q]
    end
    sort!(out)
end
@inline sf_lvl2(x::Real) = x <= 0 ? 0 : x < 0.35 ? 1 : x < 0.7 ? 2 : x < 1.1 ? 3 : x < 1.6 ? 4 : 5
@inline sf_lvl3(X, f, j) = @inbounds X[f+1, j] == 0 ? 0 : 1 + sf_lvl(X[f, j])
@inline sf_lvl(x::Real) = x < -2.9 ? 0 : x < -1.6 ? 1 : x < -0.9 ? 2 : x < -0.35 ? 3 : 4
function sf_recip_ctx!(R::Soft, n::Int, t::Int64, d::Int, rfirst::Vector{Int}, val::Vector{Int64}, pv::Int64, own::Vector{Int64}, grp::Bool)
    HI = R.HI; X = R.X; B = SF_NB
    @inbounds for j in 1:n
        c = R.cand[j]; x = R.rec[c]; e = sf_tb(t - x.lastt); a = sf_tb(R.clock + 1 - x.last); cb = min(sf_tb(Int(x.cnt)), 15)
        o = X[B+2, j] > 0 ? 1 + min(unsafe_trunc(Int, 1 / X[B+3, j]), 6) : 0
        s1 = X[B+5, j] > 0 ? 1 + sf_lvl(X[B+4, j]) : 0; s2 = X[B+7, j] > 0 ? 1 + sf_lvl(X[B+6, j]) : 0
        dn = x.day == d ? min(sf_tb(Int(x.dayn)), 15) : 0
        HI[1, j] = sf_hz(o * 8 + s1, s2); HI[2, j] = sf_hz(e, cb); HI[3, j] = sf_hz(a, dn); HI[4, j] = sf_hz(cb * 16 + dn, min(sf_tb(d - rfirst[c]), 20))
        HI[5, j] = sf_hz(sf_dist(val[c], pv), 0); HI[6, j] = sf_hz(sf_tb(sf_nearest(own, val[c]) + 1), min(blen(length(own)), 5))
        HI[7, j] = sf_hz(sf_lvl2(X[B+17, j]) * 8 + sf_lvl2(X[B+19, j]), (X[B+20, j] > 0) * 16 + min(blen(Int(x.cnt)), 15))
        HI[8, j] = grp ? sf_hz(sf_lvl3(X, B + 21, j) * 36 + sf_lvl3(X, B + 23, j) * 6 + sf_lvl3(X, B + 27, j), unsafe_trunc(Int, X[B+25, j]) * 2 + unsafe_trunc(Int, X[B+26, j])) : Int32(1)
    end
end

# Echo: people repeat old sequences and skip parts of them. From earlier visits of the item the sender used last, walk along the
# list of whoever made that visit; what lies a few steps ahead or behind is offered, with the distance as context. `at`
# keeps the sender's place in an old sequence while new items interrupt it.
mutable struct Echo
    rec::Vector{Int32}; po::Vector{Int32}; pu::Vector{Int32}; nu::Vector{Int32}     # per event: item, previous event with this item, previous and next event of this sender
    lasti::Vector{Int32}; lastu::Vector{Int32}; at::Vector{Int32}                   # last event per item and per sender; place in an old sequence per sender
    f::Vector{Int32}; b::Vector{Int32}; n::Vector{Int32}; e::Vector{Int32}; pos::Vector{Int32}; best::Vector{Int32}      # per candidate: nearest ahead, nearest behind, visits, offset from `at`, event found, its distance
    vis::Vector{Int32}
end
Echo() = Echo((Int32[] for _ in 1:14)...)
function ec_visits!(E::Echo, k::Int)
    empty!(E.vis); k <= length(E.lastu) || return
    @inbounds begin
        q = Int(E.lastu[k]); q == 0 && return
        for _ in 1:64
            x = Int(E.po[q]); x == 0 && break
            E.nu[x] != q && push!(E.vis, x)           # a run of the same item counts once
            length(E.vis) >= SF_EV && break
            q = x
        end
    end
    nothing
end
@inline function ec_walk(f::F, E::Echo, q::Int) where {F}
    x = q; @inbounds for d in 1:SF_ED; x = Int(E.nu[x]); x == 0 && break; f(Int(E.rec[x]), d, x); end
    x = q; @inbounds for d in 1:SF_ED; x = Int(E.pu[x]); x == 0 && break; f(Int(E.rec[x]), -d, x); end
    nothing
end
function ec_cands!(R::Soft, E::Echo, k::Int, ok::F) where {F}
    ec_visits!(E, k)
    for q in E.vis; ec_walk((c, d, x) -> (ok(c) && sf_cand!(R, c); nothing), E, Int(q)); end
    a = k <= length(E.at) ? Int(E.at[k]) : 0
    a > 0 && ec_walk((c, d, x) -> (ok(c) && sf_cand!(R, c); nothing), E, a)
    nothing
end
@inline ec_b(d::Integer) = d <= 6 ? Int(d) : d <= 8 ? 7 : d <= 12 ? 8 : d <= 16 ? 9 : 10
@inline ec_s(d::Integer) = d == 0 ? 0 : d > 0 ? ec_b(d) : 10 + ec_b(-d)
function ec_feats!(R::Soft, E::Echo, k::Int, n::Int)
    for v in (E.f, E.b, E.n, E.e, E.pos, E.best)
        length(v) < n && resize!(v, 2n)
        @inbounds for j in 1:n; v[j] = 0; end
    end
    for q in E.vis
        ec_walk(E, Int(q)) do c, d, x
            sf_in(R, c) || return nothing
            j = sf_slot(R, c)
            @inbounds begin
                if d > 0; (E.f[j] == 0 || d < E.f[j]) && (E.f[j] = d); else; (E.b[j] == 0 || -d < E.b[j]) && (E.b[j] = -d); end
                E.n[j] += 1; (E.best[j] == 0 || abs(d) < E.best[j]) && (E.best[j] = abs(d); E.pos[j] = x)
            end
            nothing
        end
    end
    a = k <= length(E.at) ? Int(E.at[k]) : 0
    if a > 0
        ec_walk(E, a) do c, d, x
            sf_in(R, c) || return nothing
            j = sf_slot(R, c)
            @inbounds if E.e[j] == 0 || abs(d) < abs(E.e[j]); E.e[j] = d; (E.best[j] == 0 || abs(d) <= E.best[j]) && (E.best[j] = abs(d); E.pos[j] = x); end
            nothing
        end
    end
    HI = R.HI; X = R.X; B = SF_NB
    @inbounds for j in 1:n
        o = X[B+2, j] > 0 ? 1 + min(unsafe_trunc(Int, 1 / X[B+3, j]), 6) : 0; s1 = X[B+5, j] > 0 ? 1 + sf_lvl(X[B+4, j]) : 0
        HI[9, j] = sf_hz(ec_b(E.f[j]) * 11 + ec_b(E.b[j]), min(E.n[j], 5))
        HI[10, j] = sf_hz(ec_s(E.e[j]), min(E.n[j], 2))
        HI[11, j] = sf_hz(ec_b(E.best[j]) * 8 + o, s1)
    end
end
function ec_use!(E::Echo, k::Int, r::Int, found::Int)
    while length(E.lasti) < r; push!(E.lasti, 0); end
    while length(E.lastu) < k; push!(E.lastu, 0); push!(E.at, 0); end
    i = length(E.rec) + 1; p = E.lasti[r]; q = E.lastu[k]
    push!(E.rec, r); push!(E.po, p); push!(E.pu, q); push!(E.nu, 0); q > 0 && (E.nu[q] = i); E.lasti[r] = i; E.lastu[k] = i
    if !(p > 0 && p == q)                       # not a repeat of the item just used
        found > 0 ? (E.at[k] = found) : p > 0 && (E.at[k] = p)
    end
    nothing
end

sf_class(S::Soft, c::Int) = min(sf_tb(sf_cnt(S, c)), PC_N - 1) + 1
mutable struct SFState
    M::MM; io::Coder; S::Soft; R::Soft; SP::People; RP::People; DS::Dens; DR::Dens; ids::Vector{Int64}; newh::Vector{Int}; lastk2::Vector{Int}; uni::Bool; chs::CTab
    grp::Bool; g1::CTab; g2::CTab; g3::CTab; ph::UInt64; lastg::Vector{Vector{Int32}}; cur::Vector{Int32}      # recipient groups: what this sender puts after the previous one or two; last groups
    sid::Dict{Int64,Int}; rid::Dict{Int64,Int}; sval::Vector{Int64}; rval::Vector{Int64}
    known::Vector{Int}; knownv::Vector{Int64}                      # senders in id order: indices, ids
    hist::Vector{Int}; lastd::Vector{Int}; firstd::Vector{Int}; nact::Vector{Int}; lastk::Vector{Int}
    lastr1::Vector{Int}; lastr2::Vector{Int}; sgap::Vector{Int64}; rfirst::Vector{Int}
    own::CTab; t1::CTab; t2::CTab; tprev::CTab; ts::CTab; trs::CTab
    NS::NewIds; NR::NewIds; prevr::Int; prevs::Int; pnn::Int; pk::Int; pmult::Int64; E::Echo; found::Int
end

@inline sf_rb(r::Float64) = min(8, floor(Int, -2 * log2(max(r, 1e-6)) / 1.5))      # rate bucket
# a person unknown so far. With one population (uni) the person is known in both roles from now on; the two roles then
# share ids, indices and values.
function sf_newrecipient!(s::SFState, v::Int64, d::Int)
    s.uni && return sf_newsender!(s, v, d)
    push!(s.rval, v); ni_see!(s.NR, v); r = length(s.rval); s.rid[v] = r; sf_add!(s.R); push!(s.rfirst, d)
    r
end
function sf_newsender!(s::SFState, u::Int64, d::Int)
    push!(s.sval, u); ni_see!(s.NS, u); k = length(s.sval); s.sid[u] = k; sf_add!(s.S)
    if s.uni
        ni_see!(s.NR, u); sf_add!(s.R); push!(s.rfirst, d); pc_touch!(s.SP, Int64(k), 1); pc_touch!(s.RP, Int64(k), 1)
    end
    push!(s.hist, 0); push!(s.lastd, d); push!(s.firstd, d); push!(s.nact, 0); push!(s.lastk, 0)
    push!(s.lastr1, 0); push!(s.lastr2, 0); push!(s.sgap, 0); push!(s.newh, 0); push!(s.lastk2, 0); push!(s.lastg, Int32[])
    ip = searchsortedfirst(s.knownv, u); insert!(s.known, ip, k); insert!(s.knownv, ip, u)
    k
end

# all senders of a crowded timestamp: number of new ones, one bit per known sender, then the new ids in order
function sf_sweep!(s::SFState, us::Vector{Int64}, ns::Int, d::Int, pnn::Int)
    M = s.M; io = s.io; enc = io.enc; nk = length(s.known)
    news = enc ? Int64[u for u in us if !haskey(s.sid, u)] : Int64[]
    nn = Int(muint(M, io, (A_snn, bk(pnn)), Int64(length(news))))
    nn <= ns && ns - nn <= nk || throw(ArgumentError("damaged stream"))
    left = ns - nn; inten = min(blen(div(1024 * left, max(1, nk))), 12)
    act = enc ? Set(us) : Set{Int64}(); out = Int64[]
    for q in 1:nk
        left == 0 && break
        k = s.known[q]; u = s.knownv[q]
        if left == nk - q + 1                    # everyone who remains is active
            left -= 1; push!(out, u); continue
        end
        a = d - s.lastd[k]; rate = blen(div(64 * s.nact[k], d - s.firstd[k] + 1))
        b = mbit(M, io, (A_ssw, s.hist[k] & 63, min(blen(a), 12), rate, inten), (), enc ? Int(u in act) : 0)
        b == 1 && push!(out, u)
        left -= b
    end
    pv = Int64(-1)
    for j in 1:nn
        pv += 1 + muint(M, io, (A_snsd, bk(nn)), enc ? news[j] - pv - 1 : Int64(0)); push!(out, pv)
    end
    return sort!(out), nn
end

sf_other_anchors!(N::NewIds, O::NewIds) = for i in 1:min(NR_O, length(O.lastu)); ni_anchor!(N, NR_K + NR_Q + i, O.lastu[i]); end
# a known sender outside the list: by recency and activity, or as the next one in id order; the cheaper way lately is used
function sf_known!(s::SFState, io::Coder, k::Int, ps::Int64, m::Int)
    N = s.NS; e = (m - 1) * (1 - N.rate); c = io.cost; u = io.enc ? s.sval[k] : Int64(0)
    w = argmin((N.k1, N.k2, N.k3))
    if w == 1
        k = Int(pc_code!(s.SP, io, A_ssr, Int64(k))); u = s.sval[k]; u > ps || throw(ArgumentError("damaged stream"))
    else
        u = w == 2 ? ni_among!(N, io, N.seen, N.W3, ps, e, u) : ni_known!(N, io, ps, e, u); k = s.sid[u]
    end
    a = b = f = io.cost - c
    w == 1 || (sh = Coder(IDEAL); pc_code!(s.SP, sh, A_ssr, Int64(k)); a = sh.cost)
    w == 2 || (sh = Coder(IDEAL); ni_among!(N, sh, N.seen, N.W3, ps, e, u); b = sh.cost)
    w == 3 || (sh = Coder(IDEAL); ni_known!(N, sh, ps, e, u); f = sh.cost)
    N.k1 = 0.95 * N.k1 + a; N.k2 = 0.95 * N.k2 + b; N.k3 = 0.95 * N.k3 + f
    return k
end

function sf_sender!(s::SFState, u::Int64, ps::Int64, m::Int, first::Bool, t::Int64, d::Int, gap::Int64)
    M = s.M; io = s.io; enc = io.enc; S = s.S
    nw = mbit(M, io, (A_ssn, min(s.pnn, 7)), (!first, min(blen(m), 6), sf_rb(s.NS.rate)), enc ? Int(!haskey(s.sid, u)) : 0)
    s.pnn = ((s.pnn << 1) | nw) & 7; s.NS.rate += 0.02 * (nw - s.NS.rate)
    ni_anchors!(s.NS); s.uni && sf_other_anchors!(s.NS, s.NR)
    nw == 1 && return ni_code!(s.NS, io, ps, m, u)
    ok = OkItem(s.sval, ps); sf_begin!(S)
    kb = ct_ctx(s.ts, Int64(s.prevs)); kq = ct_ctx(s.trs, Int64(s.prevr))
    ct_cands!(S, s.ts, kb, ok, 64); ct_cands!(S, s.trs, kq, ok, 64); sf_recents!(S, ok)
    s.uni && sf_others!(S, s.R, ok, 256)
    n = length(S.cand); k = enc ? s.sid[u] : 0
    if n > 0 && mbit(M, io, (A_ssi,), (bk(n),), enc ? Int(sf_in(S, k)) : 0) == 1
        sf_base!(S, t, d)
        N1 = ct_feats!(S, s.ts, kb, SF_NB + 1); ct_feats!(S, s.trs, kq, SF_NB + 3)
        sf_in(S, s.prevs) && (S.X[SF_NB+5, sf_slot(S, s.prevs)] = 1.0)
        s.uni && sf_other_feats!(S, s.R, n, SF_NB + 8, t)
        sd_feats!(S, n, SF_NB + 6, s.DS, s.sval)
        sf_sender_ctx!(S, n, t, d, s.lastr1, s.sgap, s.sval, s.prevs > 0 ? s.sval[s.prevs] : Int64(-1), s.uni ? s.R : nothing)
        k = sf_pick!(S, io, n, ((0, 0), (1, min(bk(N1), 8)), (2, min(blen(gap), 14))), k, m, s.sval, s.NS.rate)
    else
        k = sf_known!(s, io, k, ps, m)
    end
    return s.sval[k]
end

# candidates used lately in the other role, and what that role says about a candidate
function sf_others!(S::Soft, O::Soft, ok::OkItem, K::Int)
    c = O.head; w = 0
    @inbounds while c != 0 && w < K
        ok(c) && sf_cand!(S, c)
        c = Int(O.nxt[c]); w += 1
    end
end
function sf_other_feats!(S::Soft, O::Soft, n::Int, f::Int, t::Int64)
    X = S.X; clk = O.clock + 1
    @inbounds for j in 1:n
        c = S.cand[j]
        x = O.rec[c]; X[f, j] = sf_lc(clk - x.last) * 0.5f0; X[f+1, j] = x.lc * 0.5f0; X[f+2, j] = sf_ln1(t - x.lastt) * 0.5f0
    end
end
# recipients suggested by other people's lists: those who also chose this sender's last two recipients; with one
# population also the lists of the people this sender chose, and the people who chose this sender. The first pass
# (feat = false) collects candidates, the second one fills their features.
const SF_CH = 12; const SF_CL = 48
function sf_list!(s::SFState, w::Int, K::Int, ok::OkItem, feat::Bool, f::Int, x::Float64)
    T = s.own; R = s.R; q = ct_ctx(T, Int64(w)); q == 0 && return
    q = Int(T.head[q]); i = 0
    @inbounds while q != 0 && i < K
        c = Int(T.item[q])
        if feat
            sf_in(R, c) && (R.X[f, sf_slot(R, c)] += x)
        else
            ok(c) && sf_cand!(R, c)
        end
        q = Int(T.nxt[q]); i += 1
    end
end
function sf_social!(s::SFState, k::Int, a1::Int, a2::Int, ok::OkItem, feat::Bool)
    R = s.R; T = s.chs; B = SF_NB
    for (a, K) in ((a1, SF_CH), (a2, SF_CH ÷ 2))
        (a == 0 || (a == a2 && K == SF_CH)) && continue
        q = ct_ctx(T, Int64(a)); q == 0 && continue
        q = Int(T.head[q]); i = 0
        @inbounds while q != 0 && i < K
            w = Int(T.item[q])
            if w != k
                y = ct_ctx(s.own, Int64(w)); sf_list!(s, w, SF_CL, ok, feat, B + 17, y == 0 ? 0.0 : 1 / sqrt(1.0 + s.own.len[y])); i += 1
            end
            q = Int(T.nxt[q])
        end
    end
    if s.uni
        y = ct_ctx(s.own, Int64(k)); i = 0
        if y != 0
            q = Int(s.own.head[y])
            @inbounds while q != 0 && i < SF_CH
                sf_list!(s, Int(s.own.item[q]), SF_CL ÷ 2, ok, feat, B + 19, 0.5); q = Int(s.own.nxt[q]); i += 1
            end
        end
        y = ct_ctx(T, Int64(k))
        if y != 0
            q = Int(T.head[y])
            @inbounds while q != 0
                c = Int(T.item[q])
                feat ? (sf_in(R, c) && (R.X[B+20, sf_slot(R, c)] = 1.0)) : (ok(c) && sf_cand!(R, c))
                q = Int(T.nxt[q])
            end
        end
    end
    if feat
        X = R.X
        @inbounds for j in 1:length(R.cand)
            X[B+17, j] > 0 && (X[B+17, j] = log(1 + 4 * X[B+17, j]); X[B+18, j] = 1.0)
            X[B+19, j] > 0 && (X[B+19, j] = log(1 + X[B+19, j]))
        end
    end
end
function sf_gkey(s::SFState, k::Int, o::Int)
    n = length(s.cur); h = fm(hm(hm(SEEDC, k), n > 0 ? Int(s.cur[n]) : 0)); o == 2 && (h = fm(hm(h, n > 1 ? Int(s.cur[n-1]) : 0)))
    Int64(h >> 2)
end
sf_gall(s::SFState, k::Int) = Int64(fm(hm(s.ph, k)) >> 2)              # everything in the group so far
# last recipients of the known senders with the nearest ids below and above, and a context: how near they are, whether they agree, events of this sender
function sf_beside(s::SFState, k::Int)
    u = s.sval[k]; i = searchsortedfirst(s.knownv, u); b1 = b2 = 0; d1 = d2 = 3
    @inbounds if i > 1
        b1 = s.lastr1[s.known[i-1]]; d1 = min(blen(u - s.knownv[i-1]), 3) - 1; b1 == 0 && (d1 = 3)
    end
    @inbounds if i < length(s.known)
        b2 = s.lastr1[s.known[i+1]]; d2 = min(blen(s.knownv[i+1] - u), 3) - 1; b2 == 0 && (d2 = 3)
    end
    b1, b2, min(blen(s.nact[k]), 3) * 32 + d1 * 8 + d2 * 2 + (b1 == b2)
end
# Copying from earlier lists, whoever they belonged to: a pointer to the place where the last two recipients were last
# seen together; the entry after it is offered first.
mutable struct ListCopy
    seq::Vector{Int32}; h2::Dict{Int64,Int32}; p::Int; run::Int; hist::Int; a::Int; first::Int; ok::Vector{Float64}       # all lists, 0 after each; a: previous recipient; ok: share of right offers by run and last outcomes
end
ListCopy() = ListCopy(Int32[], Dict{Int64,Int32}(), 0, 0, 0, 0, 1, fill(0.5, 256))
const LC_MIN = 0.8                      # copies are offered when at least this share was right lately
lc_ctx(L::ListCopy) = min(L.run, 31) << 3 + L.hist & 7 + 1
function lc_next(L::ListCopy, val::Vector{Int64}, pr::Int64)          # the recipient offered, 0 if none
    L.run > 0 || return 0
    p = L.p; q = L.seq
    @inbounds while p < L.first && q[p] != 0 && val[q[p]] <= pr; p += 1; end
    L.p = p
    p < L.first ? Int(q[p]) : 0
end
function lc_see!(L::ListCopy, r::Int, x::Int)          # recipient r was coded, x was the next one in the earlier list
    x > 0 && (c = lc_ctx(L); L.ok[c] += 0.03 * ((x == r) - L.ok[c]); L.hist = (L.hist << 1 | (x == r)) & 0xffff)
    if x == r
        L.run += 1; L.p += 1
    else
        q = L.a > 0 ? get(L.h2, Int64(L.a) << 32 | r, Int32(0)) : Int32(0)
        q > 0 ? (L.p = q + 1; L.run = 1) : (L.run >>= 2)
    end
    push!(L.seq, r); L.a = r
end
function lc_end!(L::ListCopy)
    @inbounds for i in L.first+1:length(L.seq); L.h2[Int64(L.seq[i-1]) << 32 | L.seq[i]] = i; end
    push!(L.seq, 0); L.first = length(L.seq) + 1; L.a = 0; L.run = 0
end
# anchors for a recipient of sender k: the last recipients of anyone, those of k, and with one population k's own id
function sf_anchors!(s::SFState, k::Int)
    N = s.NR; ni_anchors!(N); T = s.own; q = ct_ctx(T, Int64(k)); q == 0 || (q = Int(T.head[q])); i = 1
    @inbounds while q != 0 && i <= NR_Q
        ni_anchor!(N, NR_K + i, s.rval[T.item[q]]); q = Int(T.nxt[q]); i += 1
    end
    s.uni && ni_anchor!(N, NR_K + NR_Q + 1, s.sval[k])
end
# a known recipient outside the list: by recency and activity, or near an id used lately; the cheaper way lately is used
function sf_knownr!(s::SFState, io::Coder, r::Int, pr::Int64, m::Int)
    N = s.NR; e = (m - 1) * (1 - N.rate); c = io.cost; v = io.enc ? s.rval[r] : Int64(0); w = argmin((N.k1, N.k3))
    if w == 1
        r = Int(pc_code!(s.RP, io, A_srr, Int64(r))); v = s.rval[r]; v > pr || throw(ArgumentError("damaged stream"))
    else
        v = ni_known!(N, io, pr, e, v); r = s.rid[v]
    end
    a = f = io.cost - c
    w == 1 || (sh = Coder(IDEAL); pc_code!(s.RP, sh, A_srr, Int64(r)); a = sh.cost)
    w == 2 || (sh = Coder(IDEAL); ni_known!(N, sh, pr, e, v); f = sh.cost)
    N.k1 = 0.95 * N.k1 + a; N.k3 = 0.95 * N.k3 + f
    return r
end
function sf_recipient!(s::SFState, k::Int, v::Int64, pr::Int64, jr::Int, m::Int, t::Int64, d::Int, ex::Int=0)
    M = s.M; io = s.io; enc = io.enc; R = s.R; s.found = 0
    nw = mbit(M, io, (A_srn, min(s.nact[k], 3)), (jr > 1, s.newh[k] & 7, min(blen(s.nact[k]), 6), sf_rb(s.NR.rate)), enc ? Int(!haskey(s.rid, v)) : 0); s.newh[k] = (s.newh[k] << 1 | nw) & 255; s.NR.rate += 0.02 * (nw - s.NR.rate)
    sf_anchors!(s, k)
    if nw == 1
        return sf_newrecipient!(s, ni_code!(s.NR, io, pr, m, v), d)
    end
    ok = OkItem(s.rval, pr, ex); sf_begin!(R); a1 = s.lastr1[k]; a2 = s.lastr2[k]
    ko = ct_ctx(s.own, Int64(k)); kb = ct_ctx(s.t1, Int64(a1)); kc = ct_ctx(s.t2, Int64(a1) << 32 | a2); kp = ct_ctx(s.tprev, Int64(s.prevr))
    ct_cands!(R, s.own, ko, ok, 256); ct_cands!(R, s.t1, kb, ok, 128); ct_cands!(R, s.t2, kc, ok, 64); ct_cands!(R, s.tprev, kp, ok, 64)
    sf_recents!(R, ok); pv = s.prevr > 0 ? s.rval[s.prevr] : Int64(-1)
    pv >= 0 && si_near(x -> (c = s.rid[x]; ok(c) && sf_cand!(R, c)), s.NR.seen, pv, SF_NEAR)
    a1 > 0 && a1 != s.prevr && si_near(x -> (c = s.rid[x]; ok(c) && sf_cand!(R, c)), s.NR.seen, s.rval[a1], SF_NEAR)
    kg = kh = ki = 0
    if s.grp
        kg = ct_ctx(s.g1, sf_gkey(s, k, 1)); kh = ct_ctx(s.g2, sf_gkey(s, k, 2)); ct_cands!(R, s.g1, kg, ok, 64); ct_cands!(R, s.g2, kh, ok, 64)
        ki = ct_ctx(s.g3, sf_gall(s, k)); ct_cands!(R, s.g3, ki, ok, 16)
        for c in s.lastg[k]; ok(c) && sf_cand!(R, Int(c)); end
    end
    b1, b2, bc = sf_beside(s, k)
    b1 > 0 && ok(b1) && sf_cand!(R, b1); b2 > 0 && ok(b2) && sf_cand!(R, b2)
    sf_social!(s, k, a1, a2, ok, false); s.uni && sf_others!(R, s.S, ok, 64)
    ec_cands!(R, s.E, k, ok)
    n = length(R.cand); r = enc ? s.rid[v] : 0
    if n > 0 && mbit(M, io, (A_sri, bk(n)), (min(blen(m), 12),), enc ? Int(sf_in(R, r)) : 0) == 1
        B = SF_NB; sf_base!(R, t, d)
        No = ct_feats!(R, s.own, ko, B + 1; own=true); N1 = ct_feats!(R, s.t1, kb, B + 4)
        N2 = ct_feats!(R, s.t2, kc, B + 6); ct_feats!(R, s.tprev, kp, B + 8)
        sf_in(R, a1) && (R.X[B+10, sf_slot(R, a1)] = 1.0)
        sf_in(R, a2) && (R.X[B+11, sf_slot(R, a2)] = 1.0)
        b1 > 0 && sf_in(R, b1) && (R.X[B+29, sf_slot(R, b1)] = 1.0)
        b2 > 0 && sf_in(R, b2) && (R.X[B+30, sf_slot(R, b2)] = 1.0; b1 == b2 && (R.X[B+31, sf_slot(R, b2)] = 1.0))
        if s.grp
            ct_feats!(R, s.g1, kg, B + 21); ct_feats!(R, s.g2, kh, B + 23); ct_feats!(R, s.g3, ki, B + 27); nx = true
            for c in s.lastg[k]               # the sender's last group, in id order; the first one still possible is marked
                sf_in(R, Int(c)) || continue
                R.X[B+25, sf_slot(R, c)] = 1.0; nx && (R.X[B+26, sf_slot(R, c)] = 1.0; nx = false)
            end
        end
        sf_social!(s, k, a1, a2, ok, true); s.uni && sf_other_feats!(R, s.S, n, B + 14, t)
        sd_feats!(R, n, SF_NB + 12, s.DR, s.rval)
        sf_recip_ctx!(R, n, t, d, s.rfirst, s.rval, pv, ct_ids!(s.ids, s.own, ko, s.rval), s.grp)
        ec_feats!(R, s.E, k, n)
        r = sf_pick!(R, io, n, ((0, 0), (1, min(bk(No), 8)), (2, min(bk(N1), 10)), (3, min(bk(N2), 8)), (4, min(jr, 4)), (5, bc)), r, m, s.rval, s.NR.rate)
        s.found = Int(s.E.pos[sf_slot(R, r)]); return r
    end
    if m >= SF_BIG          # many still to come: the next one is near in id order; code how many known ids are skipped
        a = pr < 0 ? 0 : si_rank(s.NR.seen, pr); q = muint2(M, io, (A_srg, min(blen(m), 14)), (A_srg, min(blen(m), 14), blen(length(s.rval)) ), enc ? Int64(si_rank(s.NR.seen, v) - a - 1) : Int64(0))
        a + q + 1 <= length(s.rval) || throw(ArgumentError("damaged stream"))
        return s.rid[si_select(s.NR.seen, a + Int(q) + 1)]
    end
    return sf_knownr!(s, io, r, pr, m)
end

# Undirected streams, stored with the smaller id first: the links of a timestamp may be grouped around their hubs instead.
# The decoder puts the smaller id first again. The hub with the most links left goes first; a timestamp is regrouped only
# when that takes clearly fewer groups (a star, not a clique).
function by_hubs(frames::Frames)
    all(e -> e[2] <= e[3], frames.ev) || return frames, false
    n = saved = 0
    for (_, f) in frames
        n += length(f); saved += length(f) - length(hubs_or_same(f))
    end
    10 * saved >= n ? (Frames(frames.ev, frames.at, true), true) : (frames, false)
end
function hubs_or_same(f::Vector{Grp})
    length(f) < 2 && return f
    h = hub_groups(f)
    4 * length(h) <= 3 * length(f) ? h : f
end
function hub_groups(f::Vector{Grp})
    nb = Dict{Int64,Dict{Int64,Int64}}()
    for g in f, (v, c) in zip(g.recs, g.cnts)
        get!(Dict{Int64,Int64}, nb, g.u)[v] = c; get!(Dict{Int64,Int64}, nb, v)[g.u] = c
    end
    ids = sort!(collect(keys(nb))); deg = Dict(x => length(nb[x]) for x in ids); left = sum(length(g.recs) for g in f)
    big = maximum(values(deg)); B = [Int64[] for _ in 1:big]; out = Grp[]          # people by links left; stale entries are skipped
    for x in reverse(ids); push!(B[deg[x]], x); end
    while left > 0
        while isempty(B[big]); big -= 1; end
        x = pop!(B[big]); deg[x] == big || continue
        r = sort!(collect(keys(nb[x]))); push!(out, Grp(x, r, Int64[nb[x][v] for v in r])); left -= length(r); deg[x] = 0
        for v in r
            v == x && continue
            delete!(nb[v], x); deg[v] -= 1; deg[v] > 0 && push!(B[deg[v]], v)
        end
        empty!(nb[x])
    end
    sort!(out, by=g -> g.u)
end
# are messages to several recipients common?
function has_groups(frames)
    a = 0; b = 0
    for (_, g) in frames, x in g
        a += 1; b += length(x.recs)
    end
    b > 1.1 * a
end
# do senders and recipients come from the same people? (at least 1 in 20 of the smaller group is in both)
function one_population(frames)
    a = Set{Int64}(); b = Set{Int64}()
    for (_, g) in frames, x in g
        push!(a, x.u); union!(b, x.recs)
    end
    20 * length(intersect(a, b)) >= min(length(a), length(b)) > 0
end

"""
    sender_first!(io, frames; np) -> events

Run the sender-first coder. When encoding, `frames` lists the groups per distinct timestamp; when decoding pass `nothing`.
"""
# =====================================================================================================
# Small counts (events per pair, recipients per sender): the probability of the plain model is one input
# of a mixer whose other inputs are adaptive counters in richer contexts (who sends, their last counts, ...).
# It starts as the plain model.
# =====================================================================================================
const CX_IN = 2; const CX_LR = 0.003; const CX_LR0 = 0.02; const CX_SLOW = 250.0; const CX_S = 64
mutable struct CntMix
    n::Int; p::Vector{Float32}; c::Vector{UInt16}; mask::UInt64; h::Vector{UInt64}; ix::Vector{Int}; x::Vector{Float64}
    w::Matrix{Float64}; k::Vector{Int}; a::Matrix{Float64}; pm::Float64; node::Int64; s::Int; j::Int; fr::Float64
end
function CntMix(n::Int, ev::Int)
    b = clamp(blen(ev) + 3, 12, 22); w = zeros(CX_IN * n + 2, CX_S); w[1, :] .= 1.0
    CntMix(n, fill(0.5f0, 1 << b), zeros(UInt16, 1 << b), UInt64((1 << b) - 1), zeros(UInt64, n), zeros(Int, n), zeros(CX_IN * n + 2), w, zeros(Int, CX_S),
           [sq((i - 16) / 2) for i in 0:32, _ in 1:CX_S], 0.5, 0, 1, 0, 0.0)
end
@inline cx_set!(C::CntMix, i::Int, a::Integer, b::Integer=0, c::Integer=0) = (C.h[i] = fm(hm(hm(hm(hm(SEEDC, i), a), b), c)))
function (C::CntMix)(p0::Float64)
    x = C.x; x[1] = st(clampp(p0)); x[2] = 0.3
    y = C.w[1, C.s] * x[1] + C.w[2, C.s] * x[2]
    @inbounds for i in 1:C.n
        q = Int(fm(hm(C.h[i], C.node)) & C.mask) + 1; C.ix[i] = q; m = Float64(C.c[q]); cf = m / (m + 0.6); p = Float64(C.p[q])
        o = 2 + CX_IN * (i - 1); x[o+1] = st(clamp(p, 1e-4, 1 - 1e-4)) * cf; x[o+2] = (p - 0.5) * 2 * cf
        y += C.w[o+1, C.s] * x[o+1] + C.w[o+2, C.s] * x[o+2]
    end
    y = clamp(y, -11.0, 11.0); C.pm = sq(y); z = (clamp(y, -7.999, 7.999) + 8) * 2; C.j = unsafe_trunc(Int, z); C.fr = z - C.j
    pa = C.a[C.j+1, C.s] * (1 - C.fr) + C.a[C.j+2, C.s] * C.fr
    return clamp(0.6 * C.pm + 0.4 * pa, 1 / 65536, 1 - 1 / 65536)
end
function cx_learn!(C::CntMix, b::Int)
    s = C.s; C.k[s] += 1; e = max(CX_LR, CX_LR0 / (1 + C.k[s] / 500)) * (b - C.pm)
    @inbounds for i in eachindex(C.x); C.w[i, s] += e * C.x[i]; end
    j = C.j; C.a[j+1, s] += 0.02 * (1 - C.fr) * (b - C.a[j+1, s]); C.a[j+2, s] += 0.02 * C.fr * (b - C.a[j+2, s])
    @inbounds for q in C.ix
        m = min(C.c[q] + 1, 1000); C.c[q] = m; C.p[q] += Float32((b - C.p[q]) / min(m + 0.5, CX_SLOW))
    end
    return b
end
@inline cx_node!(C::CntMix, node::Integer, s::Int) = (C.node = node; C.s = s; C)
# muint2 with the mixer behind every decision
function cx_int!(C::CntMix, M::MM, io::Coder, ctx, ectx, x::Int64)::Int64
    enc = io.enc; k = 0
    while cx_learn!(C, mbit(M, io, ectx, (A_u, k), enc ? Int(blen(x + 1) - 1 > k) : 0, cx_node!(C, k, min(k, 15) + 1))) == 1
        k += 1
    end
    r = Int64(0)
    for i in k-1:-1:0
        d = k - 1 - i; vb = enc ? Int(((x + 1) >> i) & 1) : 0
        if d < 3
            cx_node!(C, 64 + ((Int64(1) << d | (r >> (i + 1))) << 6) + k, 17 + min(k, 15) + 16 * d - (d == 2 ? 1 : 0))
            bb = cx_learn!(C, mbit(M, io, ctx, (A_m, k, i, r >> (i + 1)), vb, C))
        else
            bb = mbit(M, io, A_lo, (k > 12, i), vb)
        end
        r |= Int64(bb) << i
    end
    return ((Int64(1) << k) | r) - 1
end

function sender_first!(io::Coder, frames::Union{Nothing,Frames}; np::Int=DEFAULT_CANDIDATES)
    enc = io.enc; M = MM(); nev = 0
    if enc
        for (_, g) in frames, gr in g
            nev += length(gr.recs)
        end
    end
    cap = Int(muint(M, io, A_cap, Int64(nev))) + 1
    tl = enc ? frame_times(frames) : Int64[]
    hub = false; enc && ((frames, hub) = by_hubs(frames)); hub = nbit(io, Int(hub)) == 1
    best = 0
    if enc            # four timestamp models, the cheapest is named in the header
        costs = time_costs(tl)
        best = argmin(costs) - 1
    end
    mode = msym(M, io, fm(hm(hm(SEEDC, 7), A_tmode)), 4, best)
    times = tcode(io, mode, tl)
    uni = nbit(io, enc ? Int(one_population(frames)) : 0) == 1; sid = Dict{Int64,Int}(); sval = Int64[]
    grp = nbit(io, enc ? Int(has_groups(frames)) : 0) == 1
    s = SFState(M, io, Soft(SF_WS, 2np), Soft(SF_WR, 2np)      # a person is cheaper to score than a pair: look at twice as many
                , People(), People(), Dens(), Dens(), Int64[], Int[], Int[], uni, CTab(48), grp, CTab(64), CTab(32), CTab(16), SEEDC, Vector{Int32}[], Int32[], sid, uni ? sid : Dict{Int64,Int}(), sval, uni ? sval : Int64[],
                Int[], Int64[], Int[], Int[], Int[], Int[], Int[], Int[], Int[], Int64[], Int[],
                CTab(256), CTab(256), CTab(256), CTab(64), CTab(64), CTab(64), NewIds(A_snS), NewIds(A_snR), 0, 0, 0, 1, 0, Echo(), 0)
    out = NTuple{3,Int64}[]; pns = 0; pnn = 0; none = Int64[]
    follow = uni && grp; rows = Vector{Int64}[]; inrow = Dict{Int64,Int}(); hs = hc = 0; L = ListCopy()
    CM = CntMix(11, cap); CR = CntMix(8, cap); q1 = q2 = q3 = Int64(0)          # last counts overall, and per sender and per recipient
    cs1 = Int64[]; cs2 = Int64[]; cs3 = Int64[]; csa = Float64[]; cr1 = Int64[]; ls3 = Int64[]
    for (d, t) in enumerate(times)
        length(out) >= io.next && race_meet!(io, length(out))
        g = enc ? frames[d][2] : Grp[]
        gap = d > 1 ? t - times[d-1] : Int64(0)
        ns = Int(muint(M, io, (A_sns, bk(pns)), enc ? Int64(length(g) - 1) : Int64(0))) + 1
        dense = ns > 3 && ns * SF_DENSE >= length(s.known); us = none
        if dense
            us, pnn = sf_sweep!(s, enc ? Int64[x.u for x in g] : none, ns, d, pnn); s.pnn = pnn & 7
        end
        o1 = length(out) + 1; ps = Int64(-1); follow && (empty!(rows); empty!(inrow))
        for j in 1:ns
            nxt = Int64(-1)          # groups of people linked to each other: the next sender is often the next one in the last list
            if follow && !dense && j > 1
                q = searchsortedfirst(rows[end], ps + 1); q <= length(rows[end]) && (nxt = rows[end][q])
            end
            if nxt >= 0
                b = mbit(M, io, (A_sgs, hs & 7), (hs & 255,), enc ? Int(g[j].u == nxt) : 0); hs = (hs << 1 | b) & 0xffff; b == 0 && (nxt = Int64(-1))
            end
            u = nxt >= 0 ? nxt : dense ? us[j] : sf_sender!(s, enc ? g[j].u : Int64(0), ps, ns - j + 1, j == 1, t, d, gap)
            ps = u
            k = get(s.sid, u, 0)
            k == 0 && (k = sf_newsender!(s, u, d))
            tail = none; copied = false          # ... and the recipients are the rest of that list
            if follow && (w = get(inrow, u, 0); w > 0)
                w = rows[w]; q = searchsortedfirst(w, u + 1)
                if q <= length(w)
                    tail = w[q:end]; copied = mbit(M, io, (A_sgc, hc & 7), (hc & 255, min(blen(length(tail)), 8)), enc ? Int(g[j].recs == tail) : 0) == 1; hc = (hc << 1 | copied) & 0xffff
                end
            end
            while length(cs1) < k; push!(cs1, -1); push!(cs2, -1); push!(cs3, -1); push!(csa, 0.0); push!(ls3, 0); end
            if copied
                nr = length(tail)
            else
                l1 = min(s.lastk[k], 255); l2 = min(s.lastk2[k], 255); act = min(s.nact[k], 3); bg = blen(gap)
                cx_set!(CR, 1, k); cx_set!(CR, 2, k, l1); cx_set!(CR, 3, l1, l2, min(ls3[k], 255)); cx_set!(CR, 4, min(s.pk, 255), act); cx_set!(CR, 5, bg, blen(l1))
                cx_set!(CR, 6, min(ns, 20), j == ns, blen(l1)); cx_set!(CR, 7, cs1[k], blen(l1)); cx_set!(CR, 8, act, blen(l1), blen(l2))
                nr = Int(cx_int!(CR, M, io, (A_snr, bk(s.lastk[k]), bk(s.pk)), (A_snr, min(s.lastk[k], 40), min(s.lastk2[k], 12)), enc ? Int64(length(g[j].recs) - 1) : Int64(0))) + 1
            end
            ls3[k] = s.lastk2[k]
            s.lastk2[k] = s.lastk[k]; s.lastk[k] = nr; s.pk = nr; pr = Int64(-1)
            for jr in 1:nr
                x = grp && !copied ? lc_next(L, s.rval, pr) : 0; hit = false; ex = 0
                if x > 0 && L.ok[lc_ctx(L)] >= LC_MIN
                    hit = mbit(M, io, (A_slc, min(L.run, 24), L.hist & 3), (L.hist & 255, min(blen(nr - jr + 1), 9)), enc ? Int(g[j].recs[jr] == s.rval[x]) : 0) == 1; ex = x
                end
                r = copied ? s.rid[tail[jr]] : hit ? x : sf_recipient!(s, k, enc ? g[j].recs[jr] : Int64(0), pr, jr, nr - jr + 1, t, d, ex); v = s.rval[r]; pr = v
                grp && lc_see!(L, r, x)
                while length(cr1) < r; push!(cr1, -1); end
                c1 = min(cs1[k], 255); c2 = min(cs2[k], 255); c3 = min(cs3[k], 255); ca = unsafe_trunc(Int, 4 * csa[k]); n1 = min(nr, 6); fi = Int(jr == 1); o1c = min(cr1[r], 255)
                cx_set!(CM, 1, k); cx_set!(CM, 2, k, c1); cx_set!(CM, 3, c1, c2, c3); cx_set!(CM, 4, min(q1, 255), min(q2, 255)); cx_set!(CM, 5, k, n1, fi); cx_set!(CM, 6, o1c, blen(c1 + 1), n1)
                cx_set!(CM, 7, r, 1); cx_set!(CM, 8, ca, n1); cx_set!(CM, 9, ca, c1); cx_set!(CM, 10, blen(gap), n1, fi); cx_set!(CM, 11, k, c1, c2)
                m = cx_int!(CM, M, io, (A_smu, bk(s.pmult)), (A_smu, bk(s.pmult), min(blen(nr), 13), jr == 1), enc ? Int64(g[j].cnts[jr] - 1) : Int64(0)); s.pmult = m
                csa[k] = cs1[k] < 0 ? log2(m + 1.0) : csa[k] + (log2(m + 1.0) - csa[k]) / 6; q3 = q2; q2 = q1; q1 = m; cs3[k] = cs2[k]; cs2[k] = cs1[k]; cs1[k] = m; cr1[r] = m
                for _ in 0:m
                    push!(out, (t, u, v))
                end
                sf_use!(s.R, r, t, d); sd_use!(s.DR, v); ni_use!(s.NR, v); pc_touch!(s.RP, Int64(r), sf_class(s.R, r)); a1 = s.lastr1[k]
                ct_bump!(s.own, Int64(k), r); ct_bump!(s.chs, Int64(r), k); ct_bump!(s.t1, Int64(a1), r); ct_bump!(s.t2, Int64(a1) << 32 | s.lastr2[k], r)
                ct_bump!(s.tprev, Int64(s.prevr), r); ct_bump!(s.trs, Int64(s.prevr), k)
                s.lastr2[k] = a1; s.lastr1[k] = r; s.prevr = r; ec_use!(s.E, k, r, s.found); s.found = 0
                s.grp && (ct_bump!(s.g1, sf_gkey(s, k, 1), r); ct_bump!(s.g2, sf_gkey(s, k, 2), r); ct_bump!(s.g3, sf_gall(s, k), r); s.ph = hm(s.ph, r); push!(s.cur, Int32(r)))
            end
            grp && lc_end!(L)
            if follow
                push!(rows, Int64[s.rval[c] for c in s.cur])
                for x in rows[end]; inrow[x] = length(rows); end
            end
            s.grp && (s.lastg[k] = copy(s.cur); empty!(s.cur); s.ph = SEEDC)
            sf_cnt(s.S, k) > 0 && (s.sgap[k] = t - s.S.rec[k].lastt)
            sf_use!(s.S, k, t, d); sd_use!(s.DS, u); ni_use!(s.NS, u); pc_touch!(s.SP, Int64(k), sf_class(s.S, k)); s.prevs > 0 && ct_bump!(s.ts, Int64(s.prevs), k); s.prevs = k
            s.hist[k] = ((s.hist[k] << min(d - s.lastd[k], 8)) | 1) & 255
            s.lastd[k] = d; s.nact[k] += 1
        end
        if hub
            for i in o1:length(out); (_, a, b) = out[i]; a > b && (out[i] = (t, b, a)); end
            sort!(view(out, o1:length(out)))
        end
        pns = ns
    end
    return out
end
