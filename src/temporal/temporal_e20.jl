# The E20 coder: one routine serves as encoder and decoder (values are only read when encoding).

const NONE = typemin(Int64)
const NOU = typemin(Int64) + 1

# context atoms
const A_cap = sa("cap"); const A_tmode = sa("tmode"); const A_ns = sa("ns"); const A_k1 = sa("k1")
const A_pseen = sa("pseen"); const A_pin2 = sa("pin2"); const A_prank = sa("prank"); const A_pix = sa("pix"); const A_pmn = sa("pmn")
const A_dir = sa("dir"); const A_npself = sa("npself"); const A_cin1 = sa("cin1"); const A_crk1 = sa("crk1")
const A_exg = sa("exg"); const A_sin2 = sa("sin2"); const A_rexg = sa("rexg"); const A_psk = sa("psk"); const A_psu = sa("psu")
const A_ref = sa("ref"); const A_rref = sa("rref"); const A_na = sa("na"); const A_na2 = sa("na2"); const A_k2 = sa("k2")
const A_nin = sa("nin"); const A_nrk = sa("nrk"); const A_cin = sa("cin"); const A_crk = sa("crk")
const A_sinm = sa("sinm"); const A_srkm = sa("srkm"); const A_sseen = sa("sseen"); const A_srank = sa("srank")
const A_npsin = sa("npsin"); const A_npsrk = sa("npsrk"); const A_hs = sa("hs"); const A_rs = sa("rs"); const A_seen = sa("seen")
const A_rg = sa("rg"); const A_nup = sa("nup"); const A_newa = sa("newa"); const A_ntin = sa("ntin"); const A_ntrk = sa("ntrk")
const A_new = sa("new"); const A_gm = sa("gm"); const A_meq = sa("meq"); const A_mult = sa("mult")
const A_snd = sa("snd"); const A_one = sa("one"); const A_add = sa("add")
const A_t1 = sa("1"); const A_tg = sa("g")
# ranker / candmix tags and source names
const T_nt = sa("nt"); const T_nps = sa("nps"); const T_one = A_one; const T_add = A_add; const T_nr = sa("nr"); const T_sndm = sa("sndm")
const N_sr = sa("sr"); const N_pp = sa("pp"); const N_lg = sa("lg"); const N_fs = sa("fs"); const N_fp = sa("fp")
const N_mtf = sa("mtf"); const N_con = sa("con"); const N_glob = sa("glob"); const N_num = sa("num"); const N_comem = sa("comem")
const N_hop2 = sa("hop2"); const N_pool = sa("pool"); const N_anc = sa("anc"); const N_co = sa("co"); const N_cnt = sa("cnt")
const N_ss = sa("ss"); const N_c0 = sa("c0"); const N_tz0 = sa("tz0")
const N_tp = [sa("tp$j") for j in 0:7]
const N_dsnd = sa("dsnd"); const N_drec = sa("drec"); const A_did = sa("did")   # pair dictionary: senders, recipients, ids

const NPK = 512; const FQK = 64; const FQR = 500; const NQW = 31; const NQP = 0.8; const NTR = 64; const NTZ = 4; const NTP = 6
const CMAX = 2048; const KMAX = 12; const NUMK = 4096; const REFC = (1.0, 0.9, 7.0, 10.0)

@inline pkey(a::Int64, b::Int64) = (a << 32) | b          # undirected pair (a <= b), ids < 2^31
@inline pk_a(k::Int64) = k >> 32
@inline pk_b(k::Int64) = k & 0xffffffff

# limits K(name) of the candidate sources
K_one(nm) = (nm == N_comem || nm == N_hop2 || nm == N_drec) ? 256 : 64
K_nps(nm) = (nm == N_sr || nm == N_pp) ? NPK : nm == N_lg ? 64 : nm == N_dsnd ? 1024 : FQK
K_nt(nm) = 4096
K_add(nm) = nm == N_pool ? 4096 : nm == N_glob ? 32 : nm == N_anc ? 64 : nm == N_num ? (1 << 20) : 64
K_nr(nm) = nm == N_cnt ? 256 : nm == N_glob ? 64 : nm == N_anc ? 64 : nm == N_num ? (1 << 20) : 256
K_sndm(nm) = nm == N_ss ? 16 : nm == N_cnt ? 128 : nm == N_c0 ? 64 : nm == N_sr ? 32 : 64

struct Grp
    u::Int64; recs::Vector{Int64}; cnts::Vector{Int64}
end
# The groups of each distinct timestamp, built when asked for: only the sorted events are kept.
struct Frames <: AbstractVector{Tuple{Int64,Vector{Grp}}}
    ev::Vector{NTuple{3,Int64}}; at::Vector{Int}; hub::Bool          # at: first event of each timestamp, then the end; hub: regrouped around hubs
end
Base.size(F::Frames) = (length(F.at) - 1,)
Base.IndexStyle(::Type{Frames}) = IndexLinear()
function Base.getindex(F::Frames, k::Int)
    @boundscheck checkbounds(F, k)
    g = groups_of(F.ev, F.at[k], F.at[k+1] - 1)
    (F.ev[F.at[k]][1], F.hub ? hubs_or_same(g) : g)
end
frame_times(F::Frames) = Int64[F.ev[F.at[k]][1] for k in 1:length(F)]

mutable struct St
    M::MM; io::Coder; enc::Bool
    P::Recency; S::Recency; SR::Recency; PR::Recency
    seenl::Vector{Int64}; newhist::Vector{Int64}
    lastact::Dict{Int64,Int}; lastrole::Dict{Int64,Int}; cS::Dict{Int64,Int}; cP::Dict{Int64,Int}
    topS::Vector{Int64}; topP::Vector{Int64}
    mtf::Dict{Int64,Vector{Int64}}; contacts::Dict{Int64,Vector{Int64}}; terr::Dict{Int64,Vector{Int64}}
    inv::Dict{Int64,Vector{Int64}}
    sid::Dict{Vector{Int64},Int}; sets::Vector{Vector{Int64}}; setsnd::Dict{Vector{Int64},Vector{Int64}}
    psid::Dict{Vector{Int64},Int}; psets::Vector{Vector{Int64}}; pslast::Dict{Int,Int64}
    lastdir::Dict{Int64,Int}; dircnt::Dict{Int64,Tuple{Int,Int}}; lastp::Int64
    pc::Dict{Int64,Int}; kr::Dict{Int64,Tuple{Int,Int}}
    recentp::Vector{Int64}
    maxid::Int64; grpnew::Int64; anch::Int64; grpp::Vector{Int64}; grpnews::Vector{Int64}; nself::Int; curk1::Int
    RK::Ranker; CM::CandMix; PMX::PairMix; SMX::PairMix; PSM::PairMix; PRS::PairRes; DRS::DirRes
    F1::Feats; F2::Feats; buf1::Vector{Int64}; buf2::Vector{Int64}
    i::Int
    dx::DictUse
    ppl::People
    M2::MM; w0::Vector{Float64}; w1::Vector{Float64}
end

const EMPTYV = Int64[]
@inline getl(d::Dict{Int64,Vector{Int64}}, k::Int64) = get!(() -> Int64[], d, k)
@inline function mtf_front!(L::Vector{Int64}, x::Int64)
    j = findfirst(==(x), L)
    j !== nothing && deleteat!(L, j)
    pushfirst!(L, x)
end
@inline bl(v::Vector{Int64}, x::Int64) = searchsortedfirst(v, x) - 1       # bisect_left
@inline br(v::Vector{Int64}, x::Int64) = searchsortedlast(v, x)            # bisect_right
@inline seenin(v::Vector{Int64}, x::Int64) = br(v, x) - bl(v, x) > 0

function ptouch!(s::St, x::Int64)
    if !rhas(s.P, x)
        insert!(s.seenl, searchsortedfirst(s.seenl, x), x); push!(s.newhist, x)
    end
    rtouch!(s.P, x); o = get(s.cS, x, 0)
    pc_touch!(s.ppl, x, pc_class(o, get(s.cP, x, 0) - o))
end

@inline lwn(s::St) = Int(s.grpnew != NONE && s.anch == s.grpnew)

# unseen ids y with lo < y < hi
@inline uo(s::St, lo::Int64, hi::Int64) = hi > lo ? (hi - lo - 1) - (bl(s.seenl, hi) - br(s.seenl, lo)) : Int64(0)
# unseen ids y >= 0 with |y - a0| <= d
@inline function ucnt(s::St, a0::Int64, d::Int64)
    d < 0 && return Int64(0)
    lo = max(Int64(0), a0 - d); hi = a0 + d
    return (hi - lo + 1) - (br(s.seenl, hi) - bl(s.seenl, lo))
end
function ucands(s::St, a0::Int64, d::Int64)
    c = Int64[]
    for y in (d != 0 ? (a0 - d, a0 + d) : (a0,))
        y >= 0 && !seenin(s.seenl, y) && push!(c, y)
    end
    c
end

function person!(s::St, ctx::Int64, u::Int64, v::Int64)
    x = person0!(s, ctx, u, v); s.anch = x; x
end

# new id by its distance, in unseen ids, from the anchor a0 (both sides alternating)
function new_anchor!(M::MM, io::Coder, s::St, ctx::Int64, a0::Int64, qk::Int, v::Int64)
    enc = io.enc
    zr = Int64(0)
    if enc
        d = abs(v - a0); zr = ucnt(s, a0, d - 1) + (findfirst(==(v), ucands(s, a0, d)) - 1)
    end
    z = muint(M, io, (ctx, A_new, s.anch == NONE, qk), zr)
    hi = Int64(1)
    while ucnt(s, a0, hi) <= z
        hi *= 2
    end
    lo = Int64(-1)
    while hi - lo > 1
        mid = fld(lo + hi, 2)
        ucnt(s, a0, mid) > z ? (hi = mid) : (lo = mid)
    end
    ucnt(s, a0, Int64(0)) > z && (hi = 0)
    return ucands(s, a0, hi)[z-ucnt(s, a0, hi - 1)+1]
end
# new id relative to the largest id so far: above it by distance, below it by the number of unseen ids in between
const A_nfs = sa("nfs"); const A_nfu = sa("nfu"); const A_nfd = sa("nfd")
function new_frontier!(M::MM, io::Coder, s::St, role::Int, v::Int64)
    enc = io.enc; m = s.maxid; room = uo(s, Int64(-1), m + 1)          # unseen ids below the largest id
    if room == 0 || mbit(M, io, (A_nfs, role), (), enc ? Int(v > m) : 0) == 1
        return m + 1 + muint(M, io, (A_nfu, role), enc ? v - m - 1 : Int64(0))
    end
    k = muint(M, io, (A_nfd, role), enc ? uo(s, v, m + 1) : Int64(0))
    enc && return v
    k < room || throw(ArgumentError("damaged stream"))
    lo = Int64(-1); hi = m                      # largest y with more than k unseen ids in y..m
    while hi - lo > 1
        mid = fld(lo + hi, 2)
        uo(s, mid - 1, m + 1) > k ? (lo = mid) : (hi = mid)
    end
    return lo
end

function person0!(s::St, ctx::Int64, u::Int64, v::Int64)
    M = s.M; io = s.io; enc = s.enc
    L = u != NOU ? getl(s.mtf, u) : EMPTYV
    if !isempty(L)
        hv = enc ? Int(v in L) : 0
        if mbit(M, io, ctx, (A_hs, bk(length(L))), hv) == 1
            return L[muint(M, io, (ctx, A_rs, bk(length(L))), enc ? Int64(findfirst(==(v), L) - 1) : 0)+1]
        end
    end
    if s.P.tot > 0 && mbit(M, io, ctx, (A_seen, lwn(s)), enc ? Int(rhas(s.P, v)) : 0) == 1
        return pc_code!(s.ppl, io, ctx, v)
    end
    if s.grpnew != NONE           # NEWA: distance in unseen ids from the previous new id of this group
        a = s.grpnew
        if mbit(M, io, ctx, (A_nup,), enc ? Int(v >= a) : 0) == 1
            b0 = a - 1
            z = muint(M, io, (ctx, A_newa, 1), enc ? uo(s, b0, v) : 0)
            hi = b0 + 1
            while uo(s, b0, hi + 1) < z + 1
                hi = b0 + 2 * (hi - b0)
            end
            lo = b0
            while hi - lo > 1
                mid = fld(lo + hi, 2)
                uo(s, b0, mid + 1) >= z + 1 ? (hi = mid) : (lo = mid)
            end
            x = hi
        else
            z = muint(M, io, (ctx, A_newa, 0), enc ? uo(s, v, a) : 0)
            lo = a - 1
            while uo(s, lo - 1, a) < z + 1
                lo = max(Int64(0), a - 2 * (a - lo))
            end
            hi = a
            while hi - lo > 1
                mid = fld(lo + hi, 2)
                uo(s, mid - 1, a) >= z + 1 ? (lo = mid) : (hi = mid)
            end
            x = lo
        end
        s.maxid = max(s.maxid, x); s.grpnew = x; push!(s.grpnews, x)
        return x
    end
    ntf = false
    F = s.F2
    if !isempty(s.grpp)          # NEWT: next unseen ids after ids introduced with the group's participants
        allz0 = Int64[]; names = Int64[]; lists = Vector{Int64}[]
        gp = s.grpp; ng = length(gp); first_ = max(1, ng - NTP + 1)
        for (j9, idx) in enumerate(ng:-1:first_)
            p9 = gp[idx]; L9 = Int64[]
            T9 = getl(s.terr, p9); f9 = max(1, length(T9) - NTR + 1)
            for yi in length(T9):-1:f9
                yy = T9[yi]; zc = 0; st9 = 0
                while zc < NTZ && st9 < 256
                    yy += 1; st9 += 1
                    rhas(s.P, yy) && continue
                    push!(L9, yy); zc += 1
                    zc == 1 && push!(allz0, yy)
                end
            end
            push!(names, N_tp[j9]); push!(lists, L9)
        end
        push!(names, N_tz0); push!(lists, allz0)
        rk_merged!(F, s.RK, T_nt, names, lists, K_nt, OkAll())
        n = nfeat(F)
        if n > 0
            ntf = true
            if mbit(M, io, ctx, (A_ntin, bk(n)), enc ? Int(fhas(F, v)) : 0) == 1
                rk_order!(F, s.RK)
                x = n <= CMAX ? cm_index!(s.CM, io, T_nt, F, v) : fcand(F, muint(M, io, (A_ntrk, bk(n)), enc ? Int64(findex(F, v)) : 0))
                rk_update!(s.RK, T_nt, F, x)
                s.maxid = max(s.maxid, x); s.grpnew = x; push!(s.grpnews, x)
                return x
            end
        end
    end
    a0 = s.anch != NONE ? s.anch : s.maxid + 1
    qk = 0
    if !isempty(s.newhist) && (s.anch == NONE || s.curk1 == 1)     # NEWQ=3
        nh = s.newhist; tl = sort(nh[max(1, length(nh) - NQW + 1):end])
        a0 = tl[min(length(tl) - 1, unsafe_trunc(Int, length(tl) * NQP))+1]; qk = 1
    end
    # two predictors of a new id; the one that was cheaper lately is used, the other one learns alongside
    role = (s.anch == NONE ? 1 : 2) + (s.curk1 == 1 ? 0 : 2); sh = Coder(IDEAL)
    if s.w1[role] < s.w0[role]
        c0 = io.cost; x = new_frontier!(s.M2, io, s, role, v); c1 = io.cost - c0
        new_anchor!(M, sh, s, ctx, a0, qk, x); c0 = sh.cost
    else
        c0 = io.cost; x = new_anchor!(M, io, s, ctx, a0, qk, v); c0 = io.cost - c0
        new_frontier!(s.M2, sh, s, role, x); c1 = sh.cost
    end
    s.w0[role] = 0.98 * s.w0[role] + c0; s.w1[role] = 0.98 * s.w1[role] + c1
    s.maxid = max(s.maxid, x); s.grpnew = x
    ntf && rk_update!(s.RK, T_nt, F, x)
    push!(s.grpnews, x)
    return x
end

function code_sender!(s::St, tag::Int64, uu::Int64)
    M = s.M; io = s.io; enc = s.enc
    return person!(s, A_snd, NOU, uu)
end

function code_nps!(s::St, uu::Int64)
    M = s.M; io = s.io; enc = s.enc; F = s.F1
    names = [N_sr, N_pp, N_lg, N_fs, N_fp]
    lists = [gtop(s.SR, NPK), gtop(s.P, NPK), s.recentp, s.topS, s.topP]
    if s.dx.on
        push!(names, N_dsnd); push!(lists, dict_senders!(s.dx))
    end
    rk_merged!(F, s.RK, T_nps, names, lists, K_nps, OkAll())
    n = nfeat(F)
    if n > 0 && mbit(M, io, A_npsin, (bk(n),), enc ? Int(fhas(F, uu)) : 0) == 1
        rk_order!(F, s.RK)
        x = n <= CMAX ? cm_index!(s.CM, io, T_nps, F, uu) : fcand(F, muint(M, io, (A_npsrk, bk(n)), enc ? Int64(findex(F, uu)) : 0))
    else
        x = code_sender!(s, A_t1, uu)
    end
    rk_update!(s.RK, T_nps, F, x)
    return x
end

function nearest64(seenl::Vector{Int64}, u::Int64)
    jn = bl(seenl, u); a_ = jn - 1; b_ = jn; nl = Int64[]; ls = length(seenl)
    while length(nl) < 64 && (a_ >= 0 || b_ < ls)
        if b_ < ls && (a_ < 0 || seenl[b_+1] - u <= u - seenl[a_+1])
            push!(nl, seenl[b_+1]); b_ += 1
        else
            push!(nl, seenl[a_+1]); a_ -= 1
        end
    end
    nl
end

# ids by decreasing count (ties: smaller id first), keeping only admissible ids and only the first K of them:
# the same prefix the ranker would read from the fully sorted list
function bycount(cc::Dict{Int64,Int}, ok, K::Int)
    kv = Tuple{Int,Int64}[]
    for (x, c) in cc
        ok(x) && push!(kv, (-c, x))
    end
    length(kv) > K ? partialsort!(kv, 1:K) : sort!(kv)
    return Int64[kv[i][2] for i in 1:min(K, length(kv))]
end
struct OkAll end
@inline (::OkAll)(c) = true
struct OkAbove
    lo::Int64
end
@inline (o::OkAbove)(c) = c > o.lo
struct OkAdd
    lo::Int64; chosen::Set{Int64}
end
@inline (o::OkAdd)(c) = c > o.lo && !(c in o.chosen)
struct OkOne
    u::Int64; PR::Recency
end
@inline (o::OkOne)(c) = c != o.u && !rhas(o.PR, pkey(min(o.u, c), max(o.u, c)))

function topk(c::Dict{Int64,Int}, K::Int)
    ks = collect(keys(c))
    lt = (x, y) -> (c[x] != c[y] ? c[x] > c[y] : x < y)
    length(ks) > K ? (partialsort!(ks, 1:K, lt=lt); ks[1:K]) : sort!(ks, lt=lt)
end

pmctx(s::St, times::Vector{Int64}, i::Int, lastk1::Int) = tkey((min(bk(i > 1 ? times[i] - times[i-1] : 0), 24) ÷ 3, lastk1))

"""
    E20!(io, frames) -> events

Run the coder. When encoding, `frames` lists the groups per distinct timestamp; when decoding pass `nothing`.
"""
function E20!(io::Coder, frames::Union{Nothing,Frames}; np::Int=DEFAULT_CANDIDATES, dict::PairDict=NODICT,
              mark::Tuple{Int,Base.RefValue{Float64}}=(0, Ref(0.0)))
    enc = io.enc; M = MM()
    multi = 0; cap = Int64(0)
    if enc
        nev = 0
        for (_, g) in frames, gr in g
            nev += sum(gr.cnts); any(>(1), gr.cnts) && (multi = 1)
        end
        cap = Int64(4 * nev + 16)
    end
    capv = muint(M, io, A_cap, cap)
    multi = nbit(io, multi)
    tl = enc ? frame_times(frames) : Int64[]
    best = 0
    if enc            # four timestamp models, the cheapest is named by a 4-symbol header
        costs = time_costs(tl)
        best = argmin(costs) - 1
    end
    mode = msym(M, io, fm(hm(hm(SEEDC, 7), A_tmode)), 4, best)
    tio_trace = io.trace
    times = tcode(io, mode, tl)

    s = St(M, io, enc, Recency(capv), Recency(capv), Recency(capv), Recency(capv), Int64[], Int64[],
           Dict{Int64,Int}(), Dict{Int64,Int}(), Dict{Int64,Int}(), Dict{Int64,Int}(), Int64[], Int64[],
           Dict{Int64,Vector{Int64}}(), Dict{Int64,Vector{Int64}}(), Dict{Int64,Vector{Int64}}(), Dict{Int64,Vector{Int64}}(),
           Dict{Vector{Int64},Int}(), Vector{Int64}[], Dict{Vector{Int64},Vector{Int64}}(),
           Dict{Vector{Int64},Int}(), Vector{Int64}[], Dict{Int,Int64}(),
           Dict{Int64,Int}(), Dict{Int64,Tuple{Int,Int}}(), NONE, Dict{Int64,Int}(), Dict{Int64,Tuple{Int,Int}}(),
           Int64[], -1, NONE, NONE, Int64[], Int64[], 0, 0,
           Ranker(), CandMix(), PairMix(HCTX=true, NP=np), PairMix(NP=np), PairMix(NP=np), PairRes(np=np), DirRes(),
           Feats(), Feats(), Int64[], Int64[], 0, DictUse(dict), People(), MM(), zeros(4), zeros(4))
    out = NTuple{3,Int64}[]
    pk = 0; lastk1 = 0; pns = 0; gi = 0; lastm = Dict{Int64,Int}(); prevgm = 1
    lastp = NONE
    for i in eachindex(times)
        t = times[i]; i0 = i - 1; s.i = i0
        length(out) >= io.next && race_meet!(io, length(out))
        g = enc ? frames[i][2] : Grp[]
        if i0 % FQR == 0
            s.topS = topk(s.cS, FQK); s.topP = topk(s.cP, FQK)
        end
        ns = muint(M, io, (A_ns, bk(pns)), enc ? Int64(length(g) - 1) : 0) + 1; pns = ns
        for j in 1:ns
            gi += 1; gap_ = i > 1 ? times[i] - times[i-1] : Int64(0)
            s.anch = NONE; s.grpnew = NONE; empty!(s.grpp); empty!(s.grpnews)
            uu = enc ? g[j].u : Int64(0)
            Sv = enc ? g[j].recs : EMPTYV
            k = mbit(M, io, A_k1, (bk(pk), min(i > 1 ? bk(times[i] - times[i-1]) : 0, 24) ÷ 2), enc ? Int(length(Sv) == 1) : 0)
            s.curk1 = k
            local u::Int64, rec::Vector{Int64}
            u_ps = NONE
            if k == 1
                vv = enc ? Sv[1] : Int64(0)
                p = enc ? pkey(min(uu, vv), max(uu, vv)) : Int64(0)
                if s.PR.tot > 0 && mbit(M, io, A_pseen, (), enc ? Int(rhas(s.PR, p)) : 0) == 1
                    PMX = s.PMX
                    n = pm_cands!(PMX); inq = true
                    pos_ = enc ? pm_pos(PMX, p, n) : -1
                    if npairs(PMX) > n
                        inq = mbit(M, io, A_pin2, (), Int(pos_ >= 0)) == 1
                    end
                    if inq      # probabilities are needed only now (building them has no side effect)
                        pm_probs!(PMX, pmctx(s, times, i, lastk1), n)
                        pm = pr_adjust!(s.PRS, PMX, n, gi, times[i], gap_)
                        pos = catp(io, pm, n, pos_)
                        pm_learn!(PMX, pos); p = PMX.keys[PMX.cand[pos+1]]
                        pr_learn!(s.PRS, pos)
                    else
                        PR = s.PR
                        r0 = enc ? rrank(PR, p) : 0
                        kq = 0
                        while mbit(M, io, (A_prank,), (A_u, kq), enc ? Int(blen(r0 + 1) - 1 > kq) : 0) == 1
                            kq += 1
                        end
                        lo = (1 << kq) - 1; hi = min((1 << (kq + 1)) - 2, PR.tot - 1)
                        if kq <= KMAX && hi > lo
                            its = collect(lo:hi)
                            keyf = rr -> begin
                                q = ritem(PR, rr); a_ = pk_a(q); b_ = pk_b(q)
                                act = min(rhas(s.P, a_) ? rrank(s.P, a_) : 1 << 30, rhas(s.P, b_) ? rrank(s.P, b_) : 1 << 30)
                                (-(get(s.pc, q, 0) / (1 + act)), rr)
                            end
                            kv = [keyf(rr) for rr in its]
                            perm = sortperm(kv)
                            its = its[perm]
                            ix = muint(M, io, (A_pix, kq), enc ? Int64(findfirst(==(r0), its) - 1) : 0)
                            p = ritem(PR, its[ix+1])
                        else
                            p = ritem(PR, hi > lo ? lo + muint(M, io, (A_pmn, kq), enc ? Int64(r0 - lo) : 0) : lo)
                        end
                    end
                    pa = pk_a(p); pb = pk_b(p)
                    if pa == pb
                        lo1 = 1
                    else
                        dc = get(s.dircnt, p, (0, 0))
                        DRS = s.DRS; gg = gi; ti = times[i]
                        lo1 = mbit(M, io, A_dir, (get(s.lastdir, p, 2), Int(p == lastp), min(dc[1], 3), min(dc[2], 3)),
                                   enc ? Int(uu == pa) : 0, pf -> dr_adjust(DRS, p, pa, pb, pf, gg, ti))
                        dr_learn!(DRS, lo1)
                    end
                    u, v1 = lo1 == 1 ? (pa, pb) : (pb, pa)
                else
                    u = code_nps!(s, uu); s.anch = u; push!(s.grpp, u)
                    names = [N_mtf, N_con, N_glob, N_num, N_lg, N_fp, N_comem, N_hop2]
                    mu = getl(s.mtf, u); cu = getl(s.contacts, u)
                    cm = Int64[]; cs_ = Set{Int64}()
                    iv = getl(s.inv, u)
                    for qi in 1:min(32, length(iv))
                        for y in s.sets[iv[qi]+1]
                            y in cs_ || (push!(cs_, y); push!(cm, y))
                        end
                    end
                    h2 = Int64[]; hs_ = Set{Int64}()
                    for yi in 1:min(8, length(cu))
                        cy = getl(s.contacts, cu[yi])
                        for zi in 1:min(64, length(cy))
                            zz = cy[zi]
                            zz in hs_ || (push!(hs_, zz); push!(h2, zz))
                        end
                    end
                    lists = [mu, cu, gtop(s.P, 32), nearest64(s.seenl, u), s.recentp, s.topP, cm, h2]
                    if s.dx.on
                        push!(names, N_drec); push!(lists, get(s.dx.D.adj, u, EMPTYV))
                    end
                    lau = get(s.lastact, u, NONE)
                    ctxs = (min(bk(length(mu)), 6), Int(s.nself > 0), lau != NONE ? min(blen(i0 - lau), 14) : 15, get(s.lastrole, u, 3))
                    if mbit(M, io, A_npself, ctxs, enc ? Int(vv == uu) : 0) == 1
                        v1 = u; s.nself += 1
                    else
                        PRr = s.PR; F = s.F1
                        rk_merged!(F, s.RK, T_one, names, lists, K_one, OkOne(u, PRr))
                        n = nfeat(F)
                        if n > 0 && mbit(M, io, A_cin1, (bk(n), lwn(s)), enc ? Int(fhas(F, vv)) : 0) == 1
                            rk_order!(F, s.RK)
                            v1 = n <= CMAX ? cm_index!(s.CM, io, T_one, F, vv) : fcand(F, muint(M, io, (A_crk1, bk(n)), enc ? Int64(findex(F, vv)) : 0))
                        else
                            v1 = person!(s, A_one, u, vv)
                        end
                        rk_update!(s.RK, T_one, F, v1)
                    end
                end
                rec = [v1]
            else
                rec = EMPTYV; recset = false
                if s.S.tot > 0 && mbit(M, io, A_exg, (bk(pk),), enc ? Int(haskey(s.sid, Sv)) : 0) == 1
                    inq = false
                    if npairs(s.SMX) > 0
                        SMX = s.SMX
                        n = pm_cands!(SMX)
                        pos_ = enc ? pm_pos(SMX, Int64(s.sid[Sv]), n) : -1
                        inq = mbit(M, io, A_sin2, (), Int(pos_ >= 0)) == 1
                        if inq
                            pm_probs!(SMX, pmctx(s, times, i, lastk1), n)
                            pos = catp(io, SMX.pm, n, pos_)
                            pm_learn!(SMX, pos); rec = s.sets[SMX.keys[SMX.cand[pos+1]]+1]
                        end
                    end
                    if !inq
                        rec = s.sets[ritem(s.S, muint(M, io, (A_rexg,), enc ? Int64(rrank(s.S, s.sid[Sv])) : 0))+1]
                    end
                    k = length(rec); recset = true
                else
                    if npairs(s.PSM) > 0
                        PSM = s.PSM
                        n = pm_cands!(PSM); pos_ = -1
                        if enc && !(uu in Sv)
                            pkv = sort!(vcat(Sv, uu))
                            haskey(s.psid, pkv) && (pos_ = pm_pos(PSM, Int64(s.psid[pkv]), n))
                        end
                        if mbit(M, io, A_psk, (bk(pk),), Int(pos_ >= 0)) == 1
                            pm_probs!(PSM, pmctx(s, times, i, lastk1), n)
                            pos = catp(io, PSM.pm, n, pos_)
                            pm_learn!(PSM, pos); pq = Int(PSM.keys[PSM.cand[pos+1]]); mem = s.psets[pq+1]
                            ls_ = get(s.pslast, pq, NONE)
                            SR = s.SR
                            mo = sort(mem, by=x -> (x == ls_, rhas(SR, x) ? rrank(SR, x) : 1 << 30, x))
                            u_ps = mo[muint(M, io, (A_psu, min(length(mem), 8)), enc ? Int64(findfirst(==(uu), mo) - 1) : 0)+1]
                            rec = Int64[x for x in mem if x != u_ps]; k = length(rec); recset = true
                        end
                    end
                    if !recset
                        ref = NONE
                        if enc
                            ovk = Int64[]; ovc = Dict{Int64,Int}()
                            for v in Sv
                                for q in getl(s.inv, v)
                                    c0 = get(ovc, q, 0)
                                    c0 == 0 && push!(ovk, q)
                                    ovc[q] = c0 + 1
                                end
                            end
                            best_ = REFC[4] * length(Sv)
                            for q in ovk
                                R = s.sets[q+1]; r = rrank(s.S, q)
                                cst = REFC[1] * log2(r + 2) + REFC[2] * length(R) + REFC[3] * (length(Sv) - ovc[q])
                                if cst < best_
                                    best_ = cst; ref = q
                                end
                            end
                        end
                        if s.S.tot > 0 && mbit(M, io, A_ref, (bk(k),), Int(ref != NONE)) == 1
                            q = ritem(s.S, muint(M, io, (A_rref, bk(k)), enc ? Int64(rrank(s.S, ref)) : 0))
                            R = s.sets[q+1]; kept = Int64[]; pb = 1
                            for (a0, x) in enumerate(R)
                                a = a0 - 1
                                krx = get(s.kr, x, (0, 0))
                                b = mbit(M, io, A_m, (pb, min(4, bk(length(kept))), min(4, bk(length(R) - a)), min(3, a), min(3, bk(krx[2])), (4 * krx[1]) ÷ (krx[2] + 1)),
                                         enc ? Int(insorted(x, Sv)) : 0)
                                s.kr[x] = (krx[1] + b, krx[2] + 1)
                                pb = 2 + b
                                b == 1 && push!(kept, x)
                            end
                            nk = length(kept)
                            need = nk >= 2 ? muint(M, io, (A_na, min(4, bk(nk)), min(4, bk(length(R) - nk))), enc ? Int64(length(Sv) - nk) : 0) :
                                   2 - nk + muint(M, io, (A_na2, nk), enc ? Int64(length(Sv) - 2) : 0)
                            k = nk + Int(need)
                            nk > 0 && (s.anch = kept[end])
                            append!(s.grpp, kept)
                            adds = Int64[]
                            rem = enc ? Int64[x for x in Sv if !(x in kept)] : EMPTYV
                            pool = Int64[]; seenp = Set{Int64}(kept); chosen = Set{Int64}(kept)
                            for x in R
                                ivx = getl(s.inv, x)
                                for qi in 1:min(4, length(ivx))
                                    for y in s.sets[ivx[qi]+1]
                                        y in seenp || (push!(seenp, y); push!(pool, y))
                                    end
                                end
                                length(pool) > 4096 && break
                            end
                            coc = Dict{Int64,Int}()
                            for x in kept
                                ivx = getl(s.inv, x)
                                for qi in 1:min(8, length(ivx))
                                    for y in s.sets[ivx[qi]+1]
                                        coc[y] = get(coc, y, 0) + 1
                                    end
                                end
                            end
                            F = s.F1
                            for a in 0:Int(need)-1
                                v = enc ? rem[a+1] : Int64(0)
                                lo = isempty(adds) ? Int64(-1) : adds[end]
                                names = Int64[N_pool, N_glob]; lists = Vector{Int64}[pool, gtop(s.P, 32)]
                                if s.anch != NONE
                                    push!(names, N_anc); push!(lists, getl(s.contacts, s.anch))
                                end
                                st_ = br(s.seenl, lo)
                                push!(names, N_num); push!(lists, s.seenl[st_+1:min(length(s.seenl), st_ + NUMK)])
                                okf = OkAdd(lo, chosen)
                                push!(names, N_co); push!(lists, bycount(coc, okf, 64))
                                rk_merged!(F, s.RK, T_add, names, lists, K_add, okf)
                                n = nfeat(F)
                                if n > 0 && mbit(M, io, A_cin, (bk(n), min(4, a), lwn(s)), enc ? Int(fhas(F, v)) : 0) == 1
                                    rk_order!(F, s.RK)
                                    v = n <= CMAX ? cm_index!(s.CM, io, T_add, F, v) : fcand(F, muint(M, io, (A_crk, bk(n)), enc ? Int64(findex(F, v)) : 0))
                                else
                                    v = person!(s, A_add, NOU, v)
                                end
                                ivv = getl(s.inv, v)
                                for qi in 1:min(8, length(ivv))
                                    for y in s.sets[ivv[qi]+1]
                                        coc[y] = get(coc, y, 0) + 1
                                    end
                                end
                                rk_update!(s.RK, T_add, F, v); s.anch = v; push!(chosen, v); push!(s.grpp, v)
                                push!(adds, v)
                                jp = findfirst(==(v), pool)
                                jp !== nothing && deleteat!(pool, jp)
                            end
                            rec = sort!(vcat(kept, adds))
                        else
                            k = Int(muint(M, io, (A_k2, bk(pk)), enc ? Int64(length(Sv) - 2) : 0)) + 2
                            vs = Int64[]; cc = Dict{Int64,Int}()
                            F = s.F1
                            for a in 0:k-1
                                v = enc ? Sv[a+1] : Int64(0); lo = isempty(vs) ? Int64(-1) : vs[end]
                                okf = OkAbove(lo)
                                names = Int64[N_cnt, N_glob]; lists = Vector{Int64}[bycount(cc, okf, 256), gtop(s.P, 64)]
                                if s.anch != NONE
                                    push!(names, N_anc); push!(lists, getl(s.contacts, s.anch))
                                end
                                st_ = br(s.seenl, lo)
                                push!(names, N_num); push!(lists, s.seenl[st_+1:min(length(s.seenl), st_ + NUMK)])
                                rk_merged!(F, s.RK, T_nr, names, lists, K_nr, okf)
                                n = nfeat(F)
                                if n > 0 && mbit(M, io, A_nin, (bk(n), min(4, a), lwn(s)), enc ? Int(fhas(F, v)) : 0) == 1
                                    rk_order!(F, s.RK)
                                    v = n <= CMAX ? cm_index!(s.CM, io, T_nr, F, v) : fcand(F, muint(M, io, (A_nrk, bk(n)), enc ? Int64(findex(F, v)) : 0))
                                else
                                    v = person!(s, A_new, NOU, v)
                                end
                                rk_update!(s.RK, T_nr, F, v); s.anch = v; push!(vs, v); push!(s.grpp, v)
                                cv = getl(s.contacts, v)
                                for xi in 1:min(64, length(cv))
                                    x = cv[xi]; cc[x] = get(cc, x, 0) + 1
                                end
                            end
                            rec = sort!(vs)
                        end
                    end
                end
                # sender predicted from the set
                if u_ps == NONE
                    cc = Dict{Int64,Int}()
                    for vi in 1:min(16, length(rec))
                        cv = getl(s.contacts, rec[vi])
                        for xi in 1:min(64, length(cv))
                            x = cv[xi]; cc[x] = get(cc, x, 0) + 1
                        end
                    end
                    ssl = get!(() -> Int64[], s.setsnd, rec)
                    names = [N_ss, N_cnt, N_c0, N_sr]
                    lists = [ssl, bycount(cc, OkAll(), 128), getl(s.contacts, rec[1]), gtop(s.SR, 32)]
                    F = s.F1
                    rk_merged!(F, s.RK, T_sndm, names, lists, K_sndm, OkAll())
                    n = nfeat(F)
                    if n > 0 && mbit(M, io, A_sinm, (bk(length(ssl)), bk(n)), enc ? Int(fhas(F, uu)) : 0) == 1
                        rk_order!(F, s.RK)
                        u = fcand(F, muint(M, io, (A_srkm, bk(length(ssl))), enc ? Int64(findex(F, uu)) : 0))   # 'sndm' is not in CMIX: rank code
                    else
                        u = code_sender!(s, A_m, uu)
                    end
                    rk_update!(s.RK, T_sndm, F, u)
                else
                    u = u_ps
                end
                if !haskey(s.sid, rec)
                    rec = copy(rec); s.sid[rec] = length(s.sets); push!(s.sets, rec)
                end
                q = s.sid[rec]; rtouch!(s.S, Int64(q))
                length(rec) > 1 && pm_use!(s.SMX, Int64(q), rec[1], rec[end])
                if !(u in rec)
                    pkv = sort!(vcat(rec, u))
                    if !haskey(s.psid, pkv)
                        s.psid[pkv] = length(s.psets); push!(s.psets, pkv)
                    end
                    pq = s.psid[pkv]
                    pm_use!(s.PSM, Int64(pq), pkv[1], pkv[end]); s.pslast[pq] = u
                end
                for v in rec
                    dq = getl(s.inv, v)
                    jq = findfirst(==(Int64(q)), dq)
                    jq !== nothing && deleteat!(dq, jq)
                    pushfirst!(dq, q)
                    length(dq) > 32 && resize!(dq, 32)
                end
                L = get!(() -> Int64[], s.setsnd, rec)
                mtf_front!(L, u); length(L) > 16 && resize!(L, 16)
            end
            pk = k; lastk1 = Int(k == 1)
            for v9 in rec
                s.lastact[v9] = i0; s.lastrole[v9] = 1
            end
            s.lastact[u] = i0; s.lastrole[u] = (u in rec) ? 2 : 0
            s.cS[u] = get(s.cS, u, 0) + 1; s.cP[u] = get(s.cP, u, 0) + 1
            for v9 in rec
                s.cP[v9] = get(s.cP, v9, 0) + 1
            end
            rtouch!(s.SR, u); ptouch!(s, u)
            pm_act!(s.PMX, u, rec); pm_act!(s.SMX, u, rec); pm_act!(s.PSM, u, rec)
            if k == 1
                r0 = rec[1]; pp_ = pkey(min(u, r0), max(u, r0)); s.lastdir[pp_] = Int(u < r0); lastp = pp_
                dc = get(s.dircnt, pp_, (0, 0)); s.dircnt[pp_] = u < r0 ? (dc[1], dc[2] + 1) : (dc[1] + 1, dc[2])
            end
            if !isempty(s.grpnews)
                for p9 in unique(vcat(u, rec))
                    T9 = getl(s.terr, p9); append!(T9, s.grpnews)
                    length(T9) > 64 && deleteat!(T9, 1:length(T9)-64)
                end
            end
            for p9 in Iterators.flatten(((u,), rec))
                mtf_front!(s.recentp, p9)
            end
            length(s.recentp) > 64 && resize!(s.recentp, 64)
            L = getl(s.mtf, u)
            for v in rec
                ptouch!(s, v)
                if k == 1
                    pq = pkey(min(u, v), max(u, v))
                    rhas(s.PR, pq) || dict_used!(s.dx, pq)
                    rtouch!(s.PR, pq); s.pc[pq] = get(s.pc, pq, 0) + 1; pm_use!(s.PMX, pq, min(u, v), max(u, v))
                    pr_use_pair!(s.PRS, Int(s.PMX.pid[pq]), u, v, gi, t); dr_single!(s.DRS, pq, u, v, gi, t)
                end
                mtf_front!(L, v)
                for (a2, b2) in ((u, v), (v, u))
                    L2 = getl(s.contacts, a2); mtf_front!(L2, b2); length(L2) > 256 && resize!(L2, 256)
                end
            end
            length(L) > 4096 && resize!(L, 4096)
            pr_group!(s.PRS, u, rec, gi, t); dr_group!(s.DRS, u, rec, gi)
            if multi == 1
                cm = enc ? g[j].cnts : EMPTYV
                m0 = 1 + Int(muint(M, io, (A_gm, min(k, 3), bk(get(lastm, u, 1) - 1), bk(prevgm - 1)), enc ? Int64(cm[1] - 1) : 0))
                eq = k > 1 ? mbit(M, io, A_meq, (m0 > 1, min(k, 3)), enc ? Int(all(==(m0), cm)) : 0) : 1
                ms = Int[m0]
                for vi in 2:length(rec)
                    push!(ms, eq == 1 ? m0 : 1 + Int(muint(M, io, (A_mult, bk(m0 - 1)), enc ? Int64(cm[vi] - 1) : 0)))
                end
                lastm[u] = m0; prevgm = m0
            else
                ms = fill(1, k)
            end
            for (v, m) in zip(rec, ms)
                for _ in 1:m
                    push!(out, (t, u, v))
                end
            end
        end
        length(out) == mark[1] && (mark[2][] = io.cost)
    end
    return out
end

insorted(x::Int64, v::Vector{Int64}) = (j = searchsortedfirst(v, x); j <= length(v) && v[j] == x)

# =====================================================================================================
# Public API
# =====================================================================================================
function groups_of(ev::Vector{NTuple{3,Int64}}, i::Int, z::Int)
    grps = Grp[]
    @inbounds while i <= z
        u = ev[i][2]; recs = Int64[]; cnts = Int64[]
        while i <= z && ev[i][2] == u
            v = ev[i][3]
            if !isempty(recs) && recs[end] == v
                cnts[end] += 1
            else
                push!(recs, v); push!(cnts, 1)
            end
            i += 1
        end
        push!(grps, Grp(u, recs, cnts))
    end
    grps
end
function frames_of(events::Vector{NTuple{3,Int64}})
    ev = issorted(events) ? events : sort(events); at = Int[]
    for i in eachindex(ev); (i == 1 || ev[i][1] != ev[i-1][1]) && push!(at, i); end
    push!(at, length(ev) + 1)
    Frames(ev, at, false)
end

function check_events(events)
    for (t, u, v) in events
        (t >= 0 && 0 <= u < 2^31 && 0 <= v < 2^31) || throw(ArgumentError("events need t >= 0 and ids in [0, 2^31)"))
    end
end
function check_candidates(c::Integer)
    MIN_CANDIDATES <= c <= MAX_CANDIDATES || throw(ArgumentError("candidates must be in [$MIN_CANDIDATES, $MAX_CANDIDATES]"))
    Int(c)
end

# one adaptive stream (no container header)
function encode_stream(events::Vector{NTuple{3,Int64}}, np::Int, dict::PairDict=NODICT, sf::Bool=false)
    io = Coder(RCENC)
    sf ? sender_first!(io, frames_of(events); np=np) : E20!(io, frames_of(events); np=np, dict=dict)
    return copy(rc_finish!(io))
end
decode_stream(bytes::Vector{UInt8}, np::Int, dict::PairDict=NODICT, sf::Bool=false) =
    sort!(sf ? sender_first!(Coder(RCDEC; data=bytes), nothing; np=np) : E20!(Coder(RCDEC; data=bytes), nothing; np=np, dict=dict))
# ideal cost in bits up to the end of event `h` (the last one of its timestamp) and of the whole stream
function stream_cost(events::Vector{NTuple{3,Int64}}, np::Int, dict::PairDict, h::Int=length(events))
    io = Coder(IDEAL); at = Ref(0.0)
    E20!(io, frames_of(events); np=np, dict=dict, mark=(h, at))
    return at[], io.cost
end

"""
    ideal_bits(events; candidates=1024, trace=false) -> (bits, coder)

Ideal code length in bits (sum of -log2 p over all coded symbols) of one stream, without range coding.
"""
function ideal_bits(events::Vector{NTuple{3,Int64}}; candidates::Integer=DEFAULT_CANDIDATES, trace::Bool=false)
    io = Coder(IDEAL; trace=trace)
    out = E20!(io, frames_of(events); np=check_candidates(candidates))
    @assert sort(out) == sort(events)
    return io.cost, io
end

function load_events(path::AbstractString)
    ev = NTuple{3,Int64}[]
    for l in eachline(path)
        isempty(l) && continue
        a, b, c = split(l, ',')
        push!(ev, (parse(Int64, a), parse(Int64, b), parse(Int64, c)))
    end
    sort!(ev)
end
function save_events(path::AbstractString, ev)
    open(path, "w") do f
        for (t, u, v) in ev
            print(f, t, ',', u, ',', v, '\n')
        end
    end
end
