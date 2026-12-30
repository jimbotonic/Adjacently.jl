# Data structures of the E20 temporal coder: recency ranks, pair mixing, residual corrections, candidate ranking.

# -----------------------------------------------------------------------------------------------------
# Recency: items ranked by last use (rank 0 = most recent), Fenwick tree over use times
# -----------------------------------------------------------------------------------------------------
const DEAD = typemin(Int64)
mutable struct Recency
    n::Int; t::Vector{Int32}; pos::Dict{Int64,Int}; at::Vector{Int64}; T::Int; tot::Int; top::Int
end
Recency(cap::Integer=0) = Recency(1024, zeros(Int32, 1024), Dict{Int64,Int}(), fill(DEAD, 1024), 0, 0, 1024)
# out of slots: renumber the live ones, so memory follows the number of items and not the number of uses
function rc_compact!(R::Recency)
    live = Int64[R.at[i] for i in 1:R.T if R.at[i] != DEAD]; m = length(live)
    n = max(1024, nextpow(2, 2m + 2)); R.n = n; R.top = n; R.t = zeros(Int32, n); R.at = fill(DEAD, n)
    @inbounds for i in 1:m
        R.at[i] = live[i]; R.pos[live[i]] = i; R.t[i] = 1
    end
    @inbounds for i in 1:n
        j = i + (i & -i)
        j <= n && (R.t[j] += R.t[i])
    end
    R.T = m
end
@inline function rc_add!(R::Recency, i::Int, d::Int32)
    t = R.t; n = R.n
    @inbounds while i <= n
        t[i] += d; i += i & -i
    end
end
@inline function rc_sum(R::Recency, i::Int)
    r = 0; t = R.t
    @inbounds while i > 0
        r += t[i]; i -= i & -i
    end
    r
end
@inline function rc_sel(R::Recency, k::Int)
    p = 0; step = R.top; t = R.t; n = R.n
    @inbounds while step > 0
        q = p + step
        if q <= n && t[q] < k
            p = q; k -= t[q]
        end
        step >>= 1
    end
    p + 1
end
@inline rrank(R::Recency, x::Int64) = R.tot - rc_sum(R, R.pos[x])
@inline ritem(R::Recency, r::Integer) = R.at[rc_sel(R, R.tot - Int(r))]
@inline rhas(R::Recency, x::Int64) = haskey(R.pos, x)
function rtouch!(R::Recency, x::Int64)
    R.T == R.n && rc_compact!(R)
    p = get(R.pos, x, 0)
    if p != 0
        rc_add!(R, p, Int32(-1)); R.at[p] = DEAD; R.tot -= 1
    end
    R.T += 1; R.pos[x] = R.T; R.at[R.T] = x; rc_add!(R, R.T, Int32(1)); R.tot += 1
    nothing
end
# the K most recent items, most recent first (walk down the use times, skipping dead slots)
function gtop!(out::Vector{Int64}, R::Recency, K::Int)
    empty!(out); m = min(K, R.tot); p = R.T; at = R.at
    @inbounds while length(out) < m
        x = at[p]
        x != DEAD && push!(out, x)
        p -= 1
    end
    out
end
gtop(R::Recency, K::Int) = gtop!(Int64[], R, K)

# -----------------------------------------------------------------------------------------------------
# PairMix: probability mixing over the NP most recently used keys (pairs or sets). 7 models: rank-bucket
# histogram, count, two decayed counts, endpoint activity, count and activity within rank buckets.
# -----------------------------------------------------------------------------------------------------
mutable struct PairMix
    pid::Dict{Int64,Int32}; keys::Vector{Int64}; A::Vector{Int64}; B::Vector{Int64}
    last::Vector{Float64}; cnt::Vector{Float64}; d1::Vector{Float64}; d2::Vector{Float64}; Ld1::Vector{Float64}; Ld2::Vector{Float64}
    nxt::Vector{Int32}; prv::Vector{Int32}; head::Int32
    plast::Dict{Int64,Int}; clock::Int; pclock::Int
    hists::Dict{UInt64,Vector{Float64}}; thetas::Dict{UInt64,Vector{Float64}}
    HCTX::Bool; NP::Int; H1::Float64; H2::Float64; lr::Float64
    # scratch of the last dist() call
    cand::Vector{Int32}; P::Matrix{Float64}; w::Vector{Float64}; pm::Vector{Float64}; b::Vector{Int}
    hist::Vector{Float64}; theta::Vector{Float64}
    la::Vector{Int}; lb::Vector{Int}; tot::Vector{Float64}; bmass::Vector{Float64}; tmp::Vector{Float64}
end
function PairMix(; NP::Int=4096, H1=64.0, H2=1024.0, lr=0.2, HCTX::Bool=false)
    PairMix(Dict{Int64,Int32}(), Int64[], Int64[], Int64[], Float64[], Float64[], Float64[], Float64[], Float64[], Float64[],
            Int32[], Int32[], Int32(0), Dict{Int64,Int}(), 0, 0,
            Dict{UInt64,Vector{Float64}}(), Dict{UInt64,Vector{Float64}}(), HCTX, NP, H1, H2, lr,
            Int32[], zeros(NP, 7), zeros(7), zeros(NP), zeros(Int, NP), Float64[], Float64[],
            zeros(Int, NP), zeros(Int, NP), zeros(64), zeros(64), zeros(NP))
end
npairs(X::PairMix) = length(X.keys)

# 2^(-age/H) for the two fixed half-lives, tabulated for integer ages (same values as the direct formula)
const DECN = 1 << 16
const DEC64 = [exp2(-k / 64.0) for k in 0:DECN-1]
const DEC1K = [exp2(-k / 1024.0) for k in 0:DECN-1]
@inline function decay(age::Float64, H::Float64)
    if 0.0 <= age < DECN
        k = unsafe_trunc(Int, age)
        if k == age
            H == 64.0 && return @inbounds DEC64[k+1]
            H == 1024.0 && return @inbounds DEC1K[k+1]
        end
    end
    return exp2(-age / H)
end

# the NP most recently used keys, most recent first; returns their number
function pm_cands!(X::PairMix)
    m = length(X.keys); mc = min(m, X.NP)
    cand = X.cand; resize!(cand, mc)
    p = X.head
    @inbounds for r in 1:mc
        cand[r] = p; p = X.nxt[p]
    end
    return mc
end
# 0-based position of key in the candidate list, or -1
function pm_pos(X::PairMix, key::Int64, mc::Int)
    pj = get(X.pid, key, Int32(0))
    pj == 0 && return -1
    @inbounds for r in 1:mc
        X.cand[r] == pj && return r - 1
    end
    return -1
end
# mixture probabilities over the candidates of the last pm_cands! call
function pm_probs!(X::PairMix, ctx::UInt64, mc::Int)
    hk = X.HCTX ? ctx : UInt64(0)
    X.hist = get!(() -> fill(0.4, 64), X.hists, hk)
    X.theta = get!(() -> zeros(7), X.thetas, ctx)
    hist = X.hist; theta = X.theta
    cand = X.cand
    P = X.P; b = X.b; la = X.la; lb = X.lb; tmp = X.tmp
    @inbounds begin
        for r in 1:mc
            rank = r - 1; bb = blen(rank); b[r] = bb
            width = bb == 0 ? 1.0 : 2.0^(max(bb - 1, 0))
            P[r, 1] = hist[bb+1] / width
        end
        s = npsum(view(P, 1:mc, 1), 1, mc)
        for r in 1:mc
            P[r, 1] /= s
        end
        for r in 1:mc
            tmp[r] = X.cnt[cand[r]]
        end
        s = npsum(tmp, 1, mc)
        for r in 1:mc
            P[r, 2] = tmp[r] / s
        end
        for r in 1:mc
            age = X.clock - X.last[cand[r]]
            P[r, 3] = X.d1[cand[r]] * decay(age, X.H1) + 1e-12
            P[r, 4] = X.d2[cand[r]] * decay(age, X.H2) + 1e-12
        end
        s = npsum(view(P, 1:mc, 3), 1, mc)
        for r in 1:mc
            P[r, 3] /= s
        end
        s = npsum(view(P, 1:mc, 4), 1, mc)
        for r in 1:mc
            P[r, 4] /= s
        end
        for r in 1:mc
            la[r] = get(X.plast, X.A[cand[r]], 0); lb[r] = get(X.plast, X.B[cand[r]], 0)
            P[r, 5] = 1.0 / (1.0 + (X.pclock - la[r])) + 1.0 / (1.0 + (X.pclock - lb[r]))
        end
        s = npsum(view(P, 1:mc, 5), 1, mc)
        for r in 1:mc
            P[r, 5] /= s
        end
        nb = b[mc] + 1
        bmass = X.bmass
        for q in 1:nb
            bmass[q] = hist[q]
        end
        s = npsum(bmass, 1, nb)
        for q in 1:nb
            bmass[q] /= s
        end
        tot = X.tot
        # within(c + 0.5)
        fill!(view(tot, 1:nb), 0.0)
        for r in 1:mc
            tot[b[r]+1] += X.cnt[cand[r]] + 0.5
        end
        for r in 1:mc
            P[r, 6] = bmass[b[r]+1] * (X.cnt[cand[r]] + 0.5) / tot[b[r]+1]
        end
        # within((c + 0.5) / (1 + ar))
        fill!(view(tot, 1:nb), 0.0)
        for r in 1:mc
            ar = min(X.pclock - la[r], X.pclock - lb[r])
            tmp[r] = (X.cnt[cand[r]] + 0.5) / (1.0 + ar)
            tot[b[r]+1] += tmp[r]
        end
        for r in 1:mc
            P[r, 7] = bmass[b[r]+1] * tmp[r] / tot[b[r]+1]
        end
        w = X.w; mx = maximum(theta)
        for k in 1:7
            w[k] = exp(theta[k] - mx)
        end
        s = npsum(w, 1, 7)
        for k in 1:7
            w[k] /= s
        end
        pm = X.pm
        for r in 1:mc
            acc = w[1] * P[r, 1]
            for k in 2:7
                acc += w[k] * P[r, k]
            end
            pm[r] = acc
        end
    end
    return mc
end
function pm_learn!(X::PairMix, pos::Int)   # pos 0-based
    P = X.P; w = X.w; r = pos + 1; pmv = X.pm[r]
    @inbounds for k in 1:7
        X.theta[k] += X.lr * w[k] * (P[r, k] / pmv - 1)
    end
    X.hist[X.b[r]+1] += 1
    nothing
end
function pm_use!(X::PairMix, key::Int64, a::Int64, bb::Int64)
    i = get(X.pid, key, Int32(0))
    if i == 0
        push!(X.keys, key); i = Int32(length(X.keys)); X.pid[key] = i
        push!(X.A, a); push!(X.B, bb); push!(X.last, 0.0); push!(X.cnt, 0.0); push!(X.d1, 0.0); push!(X.d2, 0.0); push!(X.Ld1, 0.0); push!(X.Ld2, 0.0)
        push!(X.nxt, Int32(0)); push!(X.prv, Int32(0))
    else
        # unlink
        pv = X.prv[i]; nx = X.nxt[i]
        pv != 0 ? (X.nxt[pv] = nx) : (X.head = nx)
        nx != 0 && (X.prv[nx] = pv)
    end
    X.prv[i] = 0; X.nxt[i] = X.head
    X.head != 0 && (X.prv[X.head] = i)
    X.head = i
    X.clock += 1; age = X.clock - X.last[i]
    X.d1[i] = X.d1[i] * decay(age, X.H1) + 1; X.d2[i] = X.d2[i] * decay(age, X.H2) + 1
    X.Ld1[i] = LL(X.d1[i]); X.Ld2[i] = LL(X.d2[i])
    X.last[i] = X.clock; X.cnt[i] += 1
    nothing
end
function pm_act!(X::PairMix, u::Int64, rec::Vector{Int64})
    X.pclock += 1
    X.plast[u] = X.pclock
    for x in rec
        X.plast[x] = X.pclock
    end
end

# -----------------------------------------------------------------------------------------------------
# PairRes: learned log-linear correction (68 features) of PairMix's known-pair distribution
# -----------------------------------------------------------------------------------------------------
const NFEAT = 68
mutable struct PairRes
    lr::Float64; gap::Int
    lastt::Vector{Float64}; lastr::Vector{Float64}; lastu::Vector{Float64}; lastv::Vector{Float64}
    prevage::Vector{Float64}; start::Vector{Float64}; since::Vector{Float64}; cc0::Vector{Float64}; cc1::Vector{Float64}
    nn::Int
    active::Vector{Float64}; lastin::Vector{Float64}; lastout::Vector{Float64}; ns::Vector{Float64}; nr::Vector{Float64}
    inct::Vector{Float64}; rate::Vector{Float64}; hh::Matrix{Float64}
    W0::Vector{Float64}; W1::Vector{Float64}; hasW::Bool
    X::Matrix{Float64}; pr::Vector{Float64}; k::Int; n::Int; wv::Vector{Float64}; xp::Vector{Float64}
    gen::Int; nstamp::Vector{Int}; NM::Matrix{Float64}     # per-node memo of one prediction (rows: see pr_node!)
    nid::Dict{Int64,Int}                                   # node id -> dense index (memory independent of id values)
    nlist::Vector{Int}
end
@inline function pr_nidx!(R::PairRes, x::Int64)
    k = get(R.nid, x, 0)
    if k == 0
        k = length(R.nid) + 1; R.nid[x] = k
    end
    return k
end
function PairRes(; lr=0.012, gap=300, np::Int=4096)
    R = PairRes(lr, gap, Float64[], Float64[], Float64[], Float64[], Float64[], Float64[], Float64[], Float64[], Float64[],
                0, Float64[], Float64[], Float64[], Float64[], Float64[], Float64[], Float64[], zeros(24, 0),
                zeros(NFEAT), zeros(NFEAT), false, zeros(NFEAT, np), zeros(np), 0, 0, zeros(NFEAT), zeros(NFEAT),
                0, Int[], zeros(12, 0), Dict{Int64,Int}(), Int[])
    pr_grow!(R, 1024)
    R
end
function pr_grow!(R::PairRes, n::Int)
    n <= R.nn && return
    m = max(n, 2 * R.nn)
    for f in (:active, :lastin, :lastout, :ns, :nr, :inct, :rate)
        v = getfield(R, f); append!(v, zeros(m - length(v)))
    end
    hh = zeros(24, m); hh[:, 1:R.nn] .= R.hh; R.hh = hh
    append!(R.nstamp, zeros(Int, m - length(R.nstamp)))
    NM = zeros(12, m); NM[:, 1:size(R.NM, 2)] .= R.NM; R.NM = NM
    R.nn = m
end
function pr_pairgrow!(R::PairRes, j::Int)
    if length(R.lastt) < j
        m = max(j, 2 * length(R.lastt), 1024)
        for f in (:lastt, :lastr, :lastu, :lastv, :prevage, :start, :since, :cc0, :cc1)
            v = getfield(R, f); append!(v, zeros(m - length(v)))
        end
    end
end
# LL(x) = log2(x + 1) / 6, with a table for small non-negative integers (same values as the direct formula)
const LLN = 1 << 20
const LLTAB = [log2(Float64(k) + 1) / 6 for k in 0:LLN-1]
@inline function LL(x::Float64)
    if 0.0 <= x < LLN
        k = unsafe_trunc(Int, x)
        k == x && return @inbounds LLTAB[k+1]
    end
    return log2(x + 1) / 6
end

# node quantities shared by all candidates of one prediction (same expressions as in the feature list)
@inline function pr_node!(R::PairRes, x::Int, fi::Float64, ft::Float64, hour::Int)
    @inbounds begin
        NM = R.NM
        la = fi - R.active[x]; ns = R.ns[x]; nr = R.nr[x]; aa = ns + nr
        ta = ft - R.inct[x]; m = R.rate[x] * exp((R.active[x] - fi) / 64)
        NM[1, x] = la; NM[2, x] = LL(la); NM[3, x] = aa; NM[4, x] = LL(aa)
        NM[5, x] = LL((R.hh[hour, x] + 0.5) / (aa + 12) * 24)
        NM[6, x] = ta; NM[7, x] = LL(ta); NM[8, x] = m; NM[9, x] = LL(m)
        NM[10, x] = LL(fi - R.lastout[x]); NM[11, x] = LL(fi - R.lastin[x]); NM[12, x] = LL(ns) - LL(nr)
    end
    nothing
end

@inline function pr_feat!(X::Matrix{Float64}, R::PairRes, pmx::PairMix, q::Vector{Float64}, cj::Int, jj::Int, fi::Float64, ft::Float64)
    @inbounds begin
        NM = R.NM
        lr_ = R.lastr[cj]
        a = Int(R.lastu[cj]) + 1; b = Int(R.lastv[cj]) + 1
        age = fi - lr_; sec = ft - R.lastt[cj]; c = pmx.cnt[cj]
        la = NM[1, a]; lb = NM[1, b]; Lla = NM[2, a]; Llb = NM[2, b]
        aa = NM[3, a]; bb = NM[3, b]; Laa = NM[4, a]; Lbb = NM[4, b]
        d = abs(sec - R.prevage[cj])
        Lage = LL(age); Lc = LL(c); Lsec = LL(sec)
        X[1, jj] = Lage; X[2, jj] = Lc; X[3, jj] = Lage * Lc; X[4, jj] = LL(q[jj] * 4096)
        X[5, jj] = Float64(c == 1.0); X[6, jj] = Float64(age <= 4.0)
        X[7, jj] = Lla; X[8, jj] = Llb; X[9, jj] = la >= lb ? Lla : Llb; X[10, jj] = Float64(la == 1.0); X[11, jj] = Float64(lb == 1.0)
        X[12, jj] = Float64(la == age); X[13, jj] = Float64(lb == age); X[14, jj] = Float64((la == age) & (lb == age))
        X[15, jj] = Float64(R.lastin[b] == lr_); X[16, jj] = Float64(R.lastout[a] == lr_)
        X[17, jj] = Laa + Lbb             # LL(ns[a] + nr[a]) + LL(nr[b] + ns[b])
        X[18, jj] = Lsec; X[19, jj] = Float64(sec < 120.0); X[20, jj] = Float64(sec < 1200.0); X[21, jj] = Float64(sec < 86400.0)
        X[22, jj] = Lsec - Lage; X[23, jj] = LL(d); X[24, jj] = Float64(d < 10.0); X[25, jj] = Float64((d < 300.0) & (sec > 3600.0))
        X[26, jj] = cos(sec * 2 * pi / 86400); X[27, jj] = cos(sec * 2 * pi / (7 * 86400))
        ta = NM[6, a]; tb = NM[6, b]; Lta = NM[7, a]; Ltb = NM[7, b]
        m1 = NM[8, a]; m2 = NM[8, b]; Lm1 = NM[9, a]; Lm2 = NM[9, b]
        mc = min(R.cc0[cj], R.cc1[cj]); side = (1 + mc) / (2 + c)
        ad = (age + 1) * (aa + 1) / (fi + 1); bd = (age + 1) * (bb + 1) / (fi + 1)
        X[28, jj] = Laa; X[29, jj] = Lbb; X[30, jj] = Laa * Lla; X[31, jj] = Lbb * Llb; X[32, jj] = Laa * Llb; X[33, jj] = Lbb * Lla
        X[34, jj] = aa <= bb ? Laa : Lbb; X[35, jj] = aa >= bb ? Laa : Lbb
        X[36, jj] = Lm1; X[37, jj] = Lm2; X[38, jj] = m1 <= m2 ? Lm1 : Lm2; X[39, jj] = m1 >= m2 ? Lm1 : Lm2
        X[40, jj] = LL(ad); X[41, jj] = LL(bd); X[42, jj] = LL(la * (aa + 1) / fi); X[43, jj] = LL(lb * (bb + 1) / fi)
        X[44, jj] = Lta; X[45, jj] = Ltb; X[46, jj] = ta >= tb ? Lta : Ltb; X[47, jj] = ta <= tb ? Lta : Ltb
        X[48, jj] = NM[10, a]; X[49, jj] = NM[11, a]; X[50, jj] = NM[11, b]; X[51, jj] = NM[10, b]
        X[52, jj] = Float64(R.lastout[b] >= lr_); X[53, jj] = Float64(R.lastin[a] >= lr_)
        X[54, jj] = NM[12, a]; X[55, jj] = NM[12, b]
        sn = R.since[cj]
        X[56, jj] = Lage - LL(fi - R.start[cj]); X[57, jj] = LL(sn); X[58, jj] = LL(abs(age - sn)); X[59, jj] = LL(mc)
        X[60, jj] = side; X[61, jj] = side * Lage
        Ld2 = pmx.Ld2[cj]
        X[62, jj] = pmx.Ld1[cj]; X[63, jj] = Ld2; X[64, jj] = Ld2 * Lage
        X[65, jj] = NM[5, a]; X[66, jj] = NM[5, b]; X[67, jj] = Lage * Lage; X[68, jj] = Lc * Lc
    end
    nothing
end

# node memo (one column per distinct node), then one column per candidate: no column is written twice, so the
# work can be split across threads without changing any result. Contiguous chunks run as spawned tasks, which
# also works when several encoders run in parallel threads.
@inline function pr_nodes!(R, nl, lo, hi, fi, ft, hour)
    for k in lo:hi
        @inbounds pr_node!(R, nl[k], fi, ft, hour)
    end
end
@inline function pr_cols!(X, R, pmx, q, cand, wv, pr, lo, hi, fi, ft)
    for jj in lo:hi
        @inbounds pr_feat!(X, R, pmx, q, Int(cand[jj]), jj, fi, ft)
        @inbounds pr[jj] = pr_score(X, wv, q, jj)
    end
end
function pr_fill!(R::PairRes, pmx::PairMix, q::Vector{Float64}, cand::Vector{Int32}, wv::Vector{Float64}, pr::Vector{Float64},
                  X::Matrix{Float64}, nl::Vector{Int}, n::Int, fi::Float64, ft::Float64, hour::Int)
    nt = Threads.nthreads()
    if n >= 512 && nt > 1
        m = length(nl)
        @sync for c in 1:nt
            lo = div((c - 1) * m, nt) + 1; hi = div(c * m, nt)
            lo <= hi && Threads.@spawn pr_nodes!(R, nl, lo, hi, fi, ft, hour)
        end
        @sync for c in 1:nt
            lo = div((c - 1) * n, nt) + 1; hi = div(c * n, nt)
            lo <= hi && Threads.@spawn pr_cols!(X, R, pmx, q, cand, wv, pr, lo, hi, fi, ft)
        end
    else
        pr_nodes!(R, nl, 1, length(nl), fi, ft, hour)
        pr_cols!(X, R, pmx, q, cand, wv, pr, 1, n, fi, ft)
    end
    nothing
end

function pr_adjust!(R::PairRes, pmx::PairMix, n::Int, i::Int, t::Int64, g::Int64)
    cand = pmx.cand; q = pmx.pm
    if size(R.X, 2) < n
        R.X = zeros(NFEAT, n); R.pr = zeros(n)
    end
    X = R.X; fi = Float64(i); ft = Float64(t)
    hour = Int(mod(fld(t, 3600), 24)) + 1
    R.hasW = true
    k = Int(g > R.gap); R.k = k; R.n = n
    wv = R.wv
    @inbounds for f in 1:NFEAT
        wv[f] = R.W0[f] + k * R.W1[f]
    end
    pr = R.pr
    R.gen += 1; gen = R.gen; ns_ = R.nstamp; nl = R.nlist; empty!(nl)
    @inbounds for jj in 1:n          # distinct nodes of this prediction
        cj = Int(cand[jj])
        for x in (Int(R.lastu[cj]) + 1, Int(R.lastv[cj]) + 1)
            if ns_[x] != gen
                ns_[x] = gen; push!(nl, x)
            end
        end
    end
    pr_fill!(R, pmx, q, cand, wv, pr, X, nl, n, fi, ft, hour)
    s = npsum(pr, 1, n)
    @inbounds for jj in 1:n
        pr[jj] /= s
    end
    return pr
end
@inline function pr_score(X::Matrix{Float64}, wv::Vector{Float64}, q::Vector{Float64}, jj::Int)
    @inbounds begin
        z = wv[1] * X[1, jj]
        for f in 2:NFEAT
            z += wv[f] * X[f, jj]
        end
        z = min(max(z, -20.0), 20.0)
        return q[jj] * exp(z)
    end
end
function pr_learn!(R::PairRes, pos::Int)
    X = R.X; pr = R.pr; n = R.n; xp = R.xp
    fill!(xp, 0.0)
    @inbounds for jj in 1:n
        p = pr[jj]
        for f in 1:NFEAT
            xp[f] += X[f, jj] * p
        end
    end
    @inbounds for f in 1:NFEAT
        grad = R.lr * (X[f, pos+1] - xp[f])
        R.W0[f] += grad; R.W1[f] += R.k * grad
    end
end
function pr_use_pair!(R::PairRes, j::Int, u::Int64, v::Int64, i::Int, t::Int64)
    pr_pairgrow!(R, j)
    if R.lastr[j] != 0
        R.prevage[j] = t - R.lastt[j]
    end
    R.start[j] == 0 && (R.start[j] = i)
    u < v ? (R.cc1[j] += 1) : (R.cc0[j] += 1)
    R.since[j] = R.lastr[j] != 0 ? i - R.lastr[j] : 0.0
    R.lastr[j] = i; R.lastt[j] = t; R.lastu[j] = pr_nidx!(R, u) - 1; R.lastv[j] = pr_nidx!(R, v) - 1   # dense node indices
end
function pr_group!(R::PairRes, u::Int64, rec::Vector{Int64}, i::Int, t::Int64)
    ui = pr_nidx!(R, u)
    for v in rec
        pr_nidx!(R, v)
    end
    pr_grow!(R, length(R.nid))
    h = Int(mod(fld(t, 3600), 24)) + 1
    for x in Iterators.flatten(((u,), rec))
        xi = R.nid[x]
        R.hh[h, xi] += 1; R.inct[xi] = t; R.rate[xi] = R.rate[xi] * exp((R.active[xi] - i) / 64) + 1
    end
    R.active[ui] = i; R.lastout[ui] = i; R.ns[ui] += 1
    for v in rec
        vi = R.nid[v]
        R.active[vi] = i; R.lastin[vi] = i; R.nr[vi] += 1
    end
end

# -----------------------------------------------------------------------------------------------------
# DirRes: logistic correction of P(sender is the smaller id) for a single on a pair seen before as a single
# -----------------------------------------------------------------------------------------------------
mutable struct DirRes
    lr::Float64
    d::Dict{Int64,Tuple{Int,Int}}; last::Dict{Int64,Tuple{Int,Int64,Int}}
    at::Dict{Int64,Int}; ot::Dict{Int64,Int}; rt::Dict{Int64,Int}; sends::Dict{Int64,Int}; recv::Dict{Int64,Int}
    w::Vector{Float64}; x::Vector{Float64}; pr::Float64; has::Bool
end
DirRes(; lr=0.025) = DirRes(lr, Dict{Int64,Tuple{Int,Int}}(), Dict{Int64,Tuple{Int,Int64,Int}}(), Dict{Int64,Int}(),
                            Dict{Int64,Int}(), Dict{Int64,Int}(), Dict{Int64,Int}(), Dict{Int64,Int}(), zeros(25), zeros(25), 0.0, false)
@inline lg5(x) = log2(1 + x) / 5
function dr_adjust(D::DirRes, pkey::Int64, a::Int64, b::Int64, prob::Float64, i::Int, t::Int64)
    L = get(D.last, pkey, nothing)
    if L === nothing
        D.has = false; return prob
    end
    j, pt, ld = L
    prob = min(max(prob, 1e-6), 1 - 1e-6)
    sign = 2 * ld - 1; age = t - pt
    dd = D.d[pkey]
    x = D.x
    x[1] = 1; x[2] = st(prob) / 3; x[3] = sign; x[4] = sign * (i - j == 1); x[5] = sign * (age < 600)
    x[6] = sign * lg5(age); x[7] = sign * (age < 60); x[8] = sign * (age > 86400)
    x[9] = lg5(dd[2]) - lg5(dd[1]); x[10] = Int(a == b)
    o = 10
    for h in (D.at, D.ot, D.rt)
        ha = get(h, a, 0); hb = get(h, b, 0)
        x[o+1] = lg5(i - ha) - lg5(i - hb); x[o+2] = (ha == i - 1) - (hb == i - 1); x[o+3] = (ha == j) - (hb == j)
        o += 3
    end
    sa_ = get(D.sends, a, 0); sb = get(D.sends, b, 0); ra = get(D.recv, a, 0); rb = get(D.recv, b, 0)
    x[20] = lg5(sa_) - lg5(sb); x[21] = lg5(ra) - lg5(rb); x[22] = (sa_ == 0) - (sb == 0); x[23] = (sa_ < 2) - (sb < 2)
    x[24] = (ra == 0) - (rb == 0); x[25] = lg5((sa_ + 1) / (ra + 1)) - lg5((sb + 1) / (rb + 1))
    s = D.w[1] * x[1]
    for k in 2:25
        s += D.w[k] * x[k]
    end
    pr = sq(st(prob) + s)
    pr = min(max(pr, 1 / 65536), 1 - 1 / 65536)
    D.pr = pr; D.has = true
    return pr
end
function dr_learn!(D::DirRes, y::Int)
    D.has || return
    for k in 1:25
        D.w[k] += D.lr * D.x[k] * (y - D.pr)
    end
end
function dr_single!(D::DirRes, pkey::Int64, u::Int64, v::Int64, i::Int, t::Int64)
    c0, c1 = get(D.d, pkey, (0, 0))
    D.d[pkey] = u < v ? (c0, c1 + 1) : (c0 + 1, c1)
    D.last[pkey] = (i, t, Int(u < v))
end
function dr_group!(D::DirRes, u::Int64, rec::Vector{Int64}, i::Int)
    D.at[u] = i; D.ot[u] = i; D.sends[u] = get(D.sends, u, 0) + 1
    for v in rec
        D.at[v] = i; D.rt[v] = i; D.recv[v] = get(D.recv, v, 0) + 1
    end
end

# -----------------------------------------------------------------------------------------------------
# Ranker: merges candidate lists; score = sum over sources of the learned log hit rate of the candidate's
# rank bucket in that source (or of being absent). CandMix: probability mixing over the merged list.
# -----------------------------------------------------------------------------------------------------
@inline fb(r::Integer) = r < 16 ? Int(r) : (L = blen(r); 16 + 2 * (L - 5) + Int((r >> (L - 2)) & 1))
const XB = -1000          # "absent" bucket of the Ranker
const NBK = 64

mutable struct Feats
    S::Int; names::Vector{Int64}
    cands::Vector{Int64}; rk::Vector{Int32}; slot::Dict{Int64,Int32}
    order::Vector{Int32}          # slots in rank order
    sc::Vector{Float64}; mr::Vector{Int32}; acache::Vector{Float64}; keys::Vector{Tuple{Float64,Int32,Int64,Int32}}; tag::Int64
end
Feats() = Feats(0, Int64[], Int64[], Int32[], Dict{Int64,Int32}(), Int32[], Float64[], Int32[], Float64[], Tuple{Float64,Int32,Int64,Int32}[], 0)
@inline nfeat(F::Feats) = length(F.cands)
@inline fhas(F::Feats, v::Int64) = haskey(F.slot, v)
@inline fcand(F::Feats, r::Integer) = F.cands[F.order[r+1]]     # r 0-based position in order
function findex(F::Feats, v::Int64)
    s = F.slot[v]
    for r in eachindex(F.order)
        F.order[r] == s && return r - 1
    end
    error("not in order")
end

mutable struct Ranker
    h::Dict{UInt64,Int32}; h0::Vector{Int}; h1::Vector{Int}
    tot::Vector{Int}; hit::Vector{Int}
end
Ranker() = Ranker(Dict{UInt64,Int32}(), Int[], Int[], Int[], Int[])
@inline rkey(tag::Int64, nm::Int64, b::Int) = fm(hm(hm(hm(0x7f4a7c159e3779b9, tag), nm), b))

# srcs: names and lists; K(name) -> limit; ok(c) -> admissible
function rk_merged!(F::Feats, R::Ranker, tag::Int64, names::Vector{Int64}, lists::Vector{Vector{Int64}}, K, ok)
    S = length(names); F.S = S; F.names = names
    empty!(F.cands); empty!(F.rk); empty!(F.slot)
    for j in 1:S
        L = lists[j]; r = 0; KK = K(names[j])
        for c in L
            r >= KK && break
            ok(c) || continue
            s = get(F.slot, c, Int32(0))
            if s == 0
                push!(F.cands, c); s = Int32(length(F.cands)); F.slot[c] = s
                for _ in 1:S
                    push!(F.rk, Int32(-1))
                end
            end
            ix = (Int(s) - 1) * S + j
            if F.rk[ix] < 0
                F.rk[ix] = r; r += 1
            end
        end
    end
    F.tag = tag
    return F
end
# score and sort the candidates of the last rk_merged! call (needed only when the hit bit is 1)
function rk_order!(F::Feats, R::Ranker)
    S = F.S; names = F.names; tag = F.tag
    n = length(F.cands)
    resize!(F.sc, n); resize!(F.mr, n); resize!(F.order, n)
    ac = F.acache; resize!(ac, S * (NBK + 1)); fill!(ac, NaN)
    @inbounds for s in 1:n
        sc = 0.0; mr = typemax(Int32)
        for j in 1:S
            r = F.rk[(s-1)*S+j]
            bi = r >= 0 ? fb(r) + 1 : 0
            ci = (j - 1) * (NBK + 1) + bi + 1
            a = ac[ci]
            if isnan(a)
                ix = get(R.h, rkey(tag, names[j], r >= 0 ? fb(r) : XB), Int32(0))
                a = ix == 0 ? -3.0 : log((R.h0[ix] + 0.05) / (R.h1[ix] + 1.0))
                ac[ci] = a
            end
            sc += a
            r >= 0 && r < mr && (mr = r)
        end
        F.sc[s] = sc; F.mr[s] = mr; F.order[s] = s
    end
    ks = F.keys; resize!(ks, n)
    @inbounds for s in 1:n
        ks[s] = (-F.sc[s], F.mr[s], F.cands[s], Int32(s))
    end
    sort!(ks)
    @inbounds for s in 1:n
        F.order[s] = ks[s][4]
    end
    return F
end
function rk_update!(R::Ranker, tag::Int64, F::Feats, v::Int64)
    S = F.S; n = length(F.cands)
    n == 0 && return
    W = NBK + 1
    resize!(R.tot, S * W); resize!(R.hit, S * W); fill!(R.tot, 0); fill!(R.hit, 0)
    @inbounds for s in 1:n
        hit = F.cands[s] == v
        for j in 1:S
            r = F.rk[(s-1)*S+j]
            ci = (j - 1) * W + (r >= 0 ? fb(r) + 1 : 0) + 1
            R.tot[ci] += 1; hit && (R.hit[ci] += 1)
        end
    end
    @inbounds for j in 1:S, bi in 0:NBK
        ci = (j - 1) * W + bi + 1
        R.tot[ci] == 0 && continue
        key = rkey(tag, F.names[j], bi == 0 ? XB : bi - 1)
        ix = get(R.h, key, Int32(0))
        if ix == 0
            push!(R.h0, 0); push!(R.h1, 0); ix = Int32(length(R.h0)); R.h[key] = ix
        end
        R.h1[ix] += R.tot[ci]; R.h0[ix] += R.hit[ci]
    end
end

const A_RK = sa("RK")
mutable struct CandMix
    h::Dict{UInt64,Float64}; th::Dict{UInt64,Vector{Float64}}; lr::Float64
    P::Matrix{Float64}; pm::Vector{Float64}; cnt::Vector{Int}; bks::Matrix{Int}; w::Vector{Float64}
end
CandMix(; lr=0.5) = CandMix(Dict{UInt64,Float64}(), Dict{UInt64,Vector{Float64}}(), lr, zeros(0, 0), Float64[], zeros(Int, NBK + 2),
                            zeros(Int, 0, 0), Float64[])
@inline cmkey(tag::Int64, nm::Int64, b::Int) = fm(hm(hm(hm(0x3c6ef372fe94f82b, tag), nm), b))

function cm_index!(C::CandMix, io::Coder, tag::Int64, F::Feats, v::Int64)
    n = length(F.order); S = F.S; rows = S + 2
    if size(C.P, 1) < n || size(C.P, 2) < rows
        C.P = zeros(max(n, size(C.P, 1)), max(rows, size(C.P, 2))); C.bks = zeros(Int, size(C.P, 1), size(C.P, 2))
    end
    length(C.pm) < n && resize!(C.pm, n)
    P = C.P; bks = C.bks; cnt = C.cnt
    @inbounds for j in 1:S+1
        fill!(cnt, 0)
        for c in 1:n
            if j <= S
                r = F.rk[(Int(F.order[c])-1)*S+j]
                bb = r >= 0 ? fb(r) : -1
            else
                bb = fb(c - 1)
            end
            bks[c, j] = bb; cnt[bb+2] += 1
        end
        nm = j <= S ? F.names[j] : A_RK
        for c in 1:n
            bb = bks[c, j]
            P[c, j] = get(C.h, cmkey(tag, nm, bb), 0.4) / cnt[bb+2]
        end
        s = npsum(view(P, 1:n, j), 1, n)
        for c in 1:n
            P[c, j] /= s
        end
    end
    @inbounds for c in 1:n
        P[c, rows] = 1.0 / n
    end
    hk = hm(hm(UInt64(0x9b05688c2b3e6c1f), tag), S + 1)
    for j in 1:S
        hk = hm(hk, F.names[j])
    end
    th = get!(() -> zeros(rows), C.th, fm(hm(hk, A_RK)))
    length(C.w) < rows && resize!(C.w, rows)
    w = C.w; mx = maximum(th)
    @inbounds for k in 1:rows
        w[k] = exp(th[k] - mx)
    end
    s = npsum(w, 1, rows)
    @inbounds for k in 1:rows
        w[k] /= s
    end
    pm = C.pm
    @inbounds for c in 1:n
        acc = w[1] * P[c, 1]
        for k in 2:rows
            acc += w[k] * P[c, k]
        end
        pm[c] = acc
    end
    pos = catp(io, pm, n, io.enc ? findex(F, v) : 0)
    r = pos + 1
    @inbounds for k in 1:rows
        th[k] += C.lr * w[k] * (P[r, k] / pm[r] - 1)
    end
    @inbounds for j in 1:S+1
        nm = j <= S ? F.names[j] : A_RK
        key = cmkey(tag, nm, bks[r, j])
        C.h[key] = get(C.h, key, 0.4) + 1
    end
    return fcand(F, pos)
end
