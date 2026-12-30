# Static undirected graphs, coded row by row: row u lists the neighbours above u. The rows before u already give every
# neighbour w < u together with w's whole known list, so a node v that shares neighbours with u is a likely neighbour.
# Every such v gets one bit, predicted from how many common neighbours there are and how similar their lists are to u's;
# neighbours without a common neighbour are coded as gaps.

const TG_K = 9; const TG_N = 2TG_K + 1; const TG_T = 1 << 18; const TG_LR = 0.002; const TG_TOP = 6
mutable struct TriMix
    p::Matrix{Float64}; f::Matrix{Float64}; n::Matrix{Int32}            # per context: slow and fast estimates, visits
    w::Matrix{Float64}; v::Matrix{Float64}; apm::Matrix{Float64}        # two mixers and a final correction table
    ix::Vector{Int}; st::Vector{Float64}
end
@inline tg_sig(x::Float64) = 1 / (1 + exp(-x))
@inline tg_lgt(p::Float64) = log(p / (1 - p))
TriMix() = TriMix(fill(0.1, TG_T, TG_K), fill(0.1, TG_T, TG_K), zeros(Int32, TG_T, TG_K), fill(0.15, TG_N, 64), fill(0.15, TG_N, 256),
                  repeat([tg_sig(b / 2 - 8) for b in 0:32], 1, 256), zeros(Int, TG_K), zeros(TG_N))
@inline function tg_h(a::Int, b::Int, c::Int, d::Int)
    h = UInt64(17)
    for x in (a, b, c, d)
        h = (h ⊻ (x % UInt64)) * 0x9E3779B97F4A7C15; h ⊻= h >> 29
    end
    Int(h & (TG_T - 1)) + 1
end
@inline tg_hb(x::Int) = x < 3 ? x : (L = blen(x); 2L + ((x >> (L - 2)) & 1) - 1)

function tg_bit!(M::TriMix, io::Coder, s1::Int, s2::Int, bit::Int)
    st = M.st; ix = M.ix; za = 0.0; zb = 0.0
    @inbounds for k in 1:TG_K
        i = ix[k]; st[k] = tg_lgt(M.p[i, k]); st[TG_K+k] = tg_lgt(M.f[i, k])
    end
    st[TG_N] = 0.3
    @inbounds @simd for k in 1:TG_N; za += M.w[k, s1] * st[k]; end
    @inbounds @simd for k in 1:TG_N; zb += M.v[k, s2] * st[k]; end
    qa = clamp(tg_sig(za), 1e-5, 1 - 1e-5); qb = clamp(tg_sig(zb), 1e-5, 1 - 1e-5); z = (tg_lgt(qa) + tg_lgt(qb)) / 2
    x = clamp((z + 8) * 2, 0.0, 31.999); b = unsafe_trunc(Int, x); r = x - b
    q = clamp((2 * tg_sig(z) + M.apm[b+1, s2] * (1 - r) + M.apm[b+2, s2] * r) / 3, 1e-5, 1 - 1e-5)
    bit = bitp(io, q, bit); y = Float64(bit)
    M.apm[b+1, s2] += (1 - r) * 0.01 * (y - M.apm[b+1, s2]); M.apm[b+2, s2] += r * 0.01 * (y - M.apm[b+2, s2])
    ea = TG_LR * (y - qa); eb = TG_LR * (y - qb)
    @inbounds @simd for k in 1:TG_N; M.w[k, s1] += ea * st[k]; end
    @inbounds @simd for k in 1:TG_N; M.v[k, s2] += eb * st[k]; end
    @inbounds for k in 1:TG_K
        i = ix[k]; n = M.n[i, k] + 1; M.n[i, k] = min(n, 1000)
        M.p[i, k] = clamp(M.p[i, k] + (y - M.p[i, k]) / (n + 1.5), 1e-4, 1 - 1e-4)
        M.f[i, k] = clamp(M.f[i, k] + (y - M.f[i, k]) / min(n + 1.5, 24.0), 1e-3, 1 - 1e-3)
    end
    return bit
end

const A_tgx = sa("tgx"); const A_tgg = sa("tgg")
# rows[u]: sorted neighbours above u when encoding, ignored when decoding; returns the rows
function triangle_rows!(io::Coder, n::Int, rows::Vector{Vector{UInt32}})
    enc = io.enc; out = [UInt32[] for _ in 1:n]; full = [Int32[] for _ in 1:n]; M = TriMix(); G = MM(); ix = M.ix
    cnt = zeros(Int32, n); aa = zeros(n); ss = zeros(n); top = zeros(UInt8, n); mk = zeros(Int32, n); cand = Int32[]; sim = Float64[]
    for u in 1:n
        back = full[u]; k = length(back); empty!(cand); empty!(sim); row = enc ? rows[u] : UInt32[]; hit = out[u]
        for w in back; mk[w] = u; end
        for w in back
            L = full[w]; a = 1 / log(2 + length(L)); o = 0
            @inbounds for v in L; o += mk[v] == u; end
            m = (o + 0.5) / (length(L) + k - o + 2); push!(sim, m)
            @inbounds for v in L
                v > u || continue
                cnt[v] == 0 && push!(cand, v)
                cnt[v] += 1; aa[v] += a; ss[v] += m
            end
        end
        for (b, i) in enumerate(partialsortperm(sim, 1:min(TG_TOP, k), rev=true)), v in full[back[i]]
            v > u && (top[v] |= UInt8(1) << (b - 1))
        end
        sort!(cand); amax = 0.0; smax = 0.0
        for v in cand; amax = max(amax, aa[v]); smax = max(smax, ss[v]); end
        ssum = sum(sim; init=0.0); h = 0; last = 0; rec = 0.3; j = 1; ex = UInt32[]; lr = length(row)
        for v32 in cand
            v = Int(v32)
            while j <= lr && row[j] < v; push!(ex, row[j]); j += 1; end
            y = j <= lr && row[j] == v; y && (j += 1)
            c = Int(cnt[v]); q = floor(Int, 8 * rec); f = (16 * c) ÷ k; hc = tg_hb(c); hk = tg_hb(k)
            s1 = floor(Int, 24 * ss[v] / smax); s2 = floor(Int, 24 * ss[v] / ssum); dv = tg_hb(length(full[v]))
            ix[1] = tg_h(1, hc, hk, 0); ix[2] = tg_h(2, f, hc, h & 7); ix[3] = tg_h(3, floor(Int, 12 * aa[v] / amax), q, h & 3)
            ix[4] = tg_h(4, hc, dv, q); ix[5] = tg_h(5, f, h & 255, 0); ix[6] = tg_h(6, tg_hb(floor(Int, 4 * aa[v])), min(v - last, 3) * 4 + (h & 3), q)
            ix[7] = tg_h(7, s1, q, h & 3); ix[8] = tg_h(8, s2, hk, h & 1); ix[9] = tg_h(9, Int(top[v]), q, min(hc, 6))
            b = tg_bit!(M, io, min(hc, 30) * 2 + 1 + (h & 1), min(s2, 24) * 9 + min(q, 8) + 1, Int(y))
            b == 1 && push!(hit, v32)
            h = (h << 1 | b) & 255; rec += (b - rec) * 0.06; last = v
        end
        while j <= lr; push!(ex, row[j]); j += 1; end
        ne = Int(muint(G, io, (A_tgx, bk(Int64(k))), Int64(length(ex)))); pv = Int64(u); pg = Int64(0)
        for i in 1:ne
            pg = muint(G, io, (A_tgg, bk(Int64(ne)), bk(pg)), enc ? Int64(ex[i]) - pv - 1 : Int64(0)); pv += pg + 1
            pv <= n || throw(ArgumentError("damaged snapshot"))
            push!(hit, UInt32(pv))
        end
        ne > 0 && sort!(hit)
        for v in cand; cnt[v] = 0; aa[v] = 0.0; ss[v] = 0.0; top[v] = 0x00; end
        for v in hit; push!(full[u], v); push!(full[v], u); end
    end
    return out
end
