# Timestamp model with many contexts: each binary decision of a gap is predicted by several adaptive counters (recent gaps,
# recent and long-run pace, time of day, weekday, exact repeats), mixed by four logistic mixers and a last one, and corrected by two tables.
const TX_N = 30                                  # contexts per decision
struct TxC                                       # adaptive bit: fast and slow probability, uses
    p::Float32; q::Float32; n::Float32
end
const TX_IN = 3TX_N + 1; const TX_S = (64 * 8, 64 * 8, 64 * 24, 64 * 64); const TX_M = length(TX_S)
mutable struct TxModel
    t::Vector{TxC}; mask::UInt64; h::Vector{UInt64}; ix::Vector{Int}; x::Vector{Float64}
    w::NTuple{TX_M,Matrix{Float64}}; v::Matrix{Float64}; a::Matrix{Float64}; a2::Matrix{Float64}; d::Vector{Float64}; sel::Vector{Int}; hr::Int; q2::Int; ba::Int; k::Int
end
const TX_LR = 0.004; const TX_LR0 = 0.02            # mixer learning rate, and the one it starts from
const TX_LV = 0.003; const TX_W0 = 0.04            # learning rate of the last mixer; starting weights
const TX_FAST = 7.0f0; const TX_SLOW = 1000.0f0    # memory of the two probabilities, in uses
function TxModel(n::Int)
    b = clamp(blen(n) + 6, 14, 23)
    w = map(z -> (y = zeros(TX_IN, z); y[1:TX_N, :] .= TX_W0; y), TX_S)
    TxModel(fill(TxC(0.5, 0.5, 0), 1 << b), UInt64((1 << b) - 1), zeros(UInt64, TX_N), zeros(Int, TX_N), zeros(TX_IN), w, fill(1 / TX_M, TX_M, 64 * 8),
            [sq((i - 16) / 2) for i in 0:32, _ in 1:64*8], [sq((i - 16) / 2) for i in 0:32, _ in 1:64*64], zeros(TX_M), zeros(Int, TX_M), 0, 0, 0, 0)
end
@inline tx_h(a::UInt64, b::Integer) = fm(hm(a, b))
# one decision: node names the decision, s1 its place in the number, s2 the pace
function tx_bit!(M::TxModel, io::Coder, node::Int64, s1::Int, s2::Int, b::Int)::Int
    x = M.x; t = M.t; ix = M.ix; d = M.d; sel = M.sel; M.k += 1; lr = max(TX_LR, TX_LR0 / (1 + M.k / 2000))
    @inbounds for i in 1:TX_N
        k = Int(tx_h(M.h[i], node) & M.mask) + 1; ix[i] = k; c = t[k]
        cf = c.n / (c.n + 0.6); q = Float64(c.q)
        x[i] = st(clamp(q, 1e-4, 1 - 1e-4)) * cf; x[TX_N+i] = (Float64(c.p) - 0.5) * 2 * cf; x[2TX_N+i] = (q - 0.5) * 2 * min(c.n / 30, 1.0)
    end
    x[TX_IN] = 0.3; kk = (s1 - 1) & 63
    sel[1] = s1; sel[2] = min((s2 - 1) >> 1, 63) * 8 + ((s1 - 1) >> 6) + 1; sel[3] = kk * 24 + M.hr + 1; sel[4] = kk * 64 + min(M.ba, 63) + 1
    m = 0.0
    @inbounds for j in 1:TX_M
        w = M.w[j]; q = sel[j]; y = 0.0
        @simd for i in 1:TX_IN; y += w[i, q] * x[i]; end
        d[j] = clamp(y, -11.0, 11.0); m += M.v[j, s1] * d[j]
    end
    pm = sq(m); z = (clamp(m, -7.999, 7.999) + 8) * 2; j = unsafe_trunc(Int, z); fr = z - j; a = M.a; a2 = M.a2; s4 = sel[4]
    @inbounds pa = a[j+1, s1] * (1 - fr) + a[j+2, s1] * fr
    @inbounds pb = a2[j+1, s4] * (1 - fr) + a2[j+2, s4] * fr
    b = bitp(io, clamp(0.5 * pm + 0.25 * pa + 0.25 * pb, 1 / 65536, 1 - 1 / 65536), b)
    e = b - pm
    @inbounds for q in 1:TX_M
        M.v[q, s1] += TX_LV * e * d[q]; g = lr * (b - sq(d[q])); w = M.w[q]; r = sel[q]
        @simd for i in 1:TX_IN; w[i, r] += g * x[i]; end
    end
    @inbounds begin
        a[j+1, s1] += 0.02 * (1 - fr) * (b - a[j+1, s1]); a[j+2, s1] += 0.02 * fr * (b - a[j+2, s1])
        a2[j+1, s4] += 0.02 * (1 - fr) * (b - a2[j+1, s4]); a2[j+2, s4] += 0.02 * fr * (b - a2[j+2, s4])
        for i in 1:TX_N
            c = t[ix[i]]; n = c.n + 1
            t[ix[i]] = TxC(c.p + (b - c.p) / min(n + 0.5f0, TX_FAST), c.q + (b - c.q) / min(n + 0.5f0, TX_SLOW), min(n, 1000))
        end
    end
    return b
end
# a gap y >= 1: its number of bits, then the bits below the first one, high to low
function tx_int!(M::TxModel, io::Coder, y::Int64, s2::Int)::Int64
    enc = io.enc; e = enc ? blen(y) - 1 : 0; k = 0
    while tx_bit!(M, io, Int64(k), min(k, 62) + 1, s2, Int(e > k)) == 1
        k += 1; k < 62 || throw(ArgumentError("damaged stream"))
    end
    r = Int64(1)
    for i in k-1:-1:0
        d = k - 1 - i
        r = 2r + tx_bit!(M, io, Int64(64) + (r << 6) + k, min(k, 62) + 1 + 64 * min(d + 1, 7), s2, enc ? Int((y >> i) & 1) : 0)
    end
    r
end
@inline tx_q(x::Float64, s::Int) = unsafe_trunc(Int, x * s)
@inline tx_half(x) = (L = blen(x); L < 2 ? L : 2L - 2 + Int((x >> (L - 2)) & 1))      # half octaves
tx_med(r::Vector{Int64}, k::Int) = (v = sort(r[max(1, end - k + 1):end]); v[(length(v)+1)>>1])
function times_X(io::Coder, tl::Vector{Int64})
    enc = io.enc; M0 = MM(); n = Int(muint(M0, io, A_nF, enc ? Int64(length(tl)) : 0))
    out = Int64[]; n == 0 && return out
    prev = muint(M0, io, A_t0, enc ? tl[1] : 0); push!(out, prev); n == 1 && return out
    g = muint(M0, io, A_gap, enc ? reduce(gcd, (tl[i] - tl[i-1] for i in 2:n)) : 0)       # all gaps are multiples of g
    M = TxModel(n); h = M.h; f1 = 3.0; f2 = 3.0; f3 = 3.0; a = Int64(0); b = Int64(0); c = Int64(0); lg = log(2.0); f4 = 3.0; bd = 0; rc = Int64(0); R5 = Int64[]
    for i in 2:n
        hr = mod(prev ÷ 3600, 24); wd = mod(prev ÷ 86400, 7); qh = mod(prev ÷ 900, 96); ba = blen(a); bb = blen(b)
        q1 = tx_q(f1, 3); q2 = tx_q(f2, 4); q3 = tx_q(f3, 3)
        h[1] = tx_h(SEEDC, 1); h[2] = tx_h(tx_h(SEEDC, 2), ba * 64 + bb); h[3] = tx_h(tx_h(SEEDC, 3), q1); h[4] = tx_h(tx_h(SEEDC, 4), q3 * 256 + q1 ÷ 2)
        h[5] = tx_h(tx_h(SEEDC, 5), hr * 256 + q3); h[6] = tx_h(tx_h(SEEDC, 6), hr * 8 + wd); h[7] = tx_h(tx_h(SEEDC, 7), a); h[8] = tx_h(tx_h(tx_h(SEEDC, 8), a), b)
        h[9] = tx_h(tx_h(SEEDC, 9), q2); h[10] = tx_h(tx_h(SEEDC, 10), mod(prev, 60)); h[11] = tx_h(tx_h(SEEDC, 11), q2 * 64 + ba); h[12] = tx_h(tx_h(SEEDC, 12), qh * 256 + q2 ÷ 2)
        h[13] = tx_h(tx_h(SEEDC, 13), (ba * 64 + bb) * 64 + blen(c))
        bc = blen(c); q4 = tx_q(f4, 4); mi = mod(prev ÷ 60, 60)
        while i - 1 - rc > 0 && prev - out[rc+1] > 600; rc += 1; end; n10 = blen(4 * (i - 1 - rc)); M.hr = hr; M.ba = ba       # events in the last ten minutes
        h[14] = tx_h(tx_h(SEEDC, 14), (hr * 8 + wd) * 64 + ba); h[15] = tx_h(tx_h(SEEDC, 15), q4 * 32 + hr); h[16] = tx_h(tx_h(SEEDC, 16), q1 * 32 + hr)
        h[17] = tx_h(tx_h(tx_h(SEEDC, 17), a), bb * 64 + bc); h[18] = tx_h(tx_h(SEEDC, 18), ((ba * 64 + bb) * 64 + bc) * 64 + bd); h[19] = tx_h(tx_h(SEEDC, 19), mi)
        h[20] = tx_h(tx_h(SEEDC, 20), (q1 * 128 + q2 ÷ 2) * 64 + ba); h[21] = tx_h(tx_h(SEEDC, 21), max(ba, bb, bc) * 64 + min(ba, bb, bc)); h[22] = tx_h(tx_h(SEEDC, 22), n10 * 64 + ba)
        h[23] = tx_h(tx_h(SEEDC, 23), q4 * 256 + q3); h[24] = tx_h(tx_h(SEEDC, 24), (n10 * 128 + q2) * 128 + q3)
        push!(R5, a); length(R5) > 9 && popfirst!(R5); m5 = tx_med(R5, 5); m9 = tx_med(R5, 9); near = Int(4 * abs(a - m5) <= m5) * 2 + Int(4 * abs(b - m5) <= m5)
        h[25] = tx_h(tx_h(SEEDC, 25), m5); h[26] = tx_h(tx_h(SEEDC, 26), m9 * 4 + near); h[27] = tx_h(tx_h(SEEDC, 27), b); h[28] = tx_h(tx_h(SEEDC, 28), (tx_half(m5) * 64 + tx_half(m9)) * 256 + tx_half(a))
        h[29] = tx_h(tx_h(tx_h(SEEDC, 29), a), m5); h[30] = tx_h(tx_h(SEEDC, 30), tx_half(a) * 4096 + tx_half(b) * 64 + tx_half(c))
        y = tx_int!(M, io, enc ? (tl[i] - prev) ÷ g : Int64(0), clamp(q2, 0, 255) + 1)
        bd = bc; c = b; b = a; a = y; prev += y * g; push!(out, prev)
        l = log(Float64(y)) / lg; f1 += (l - f1) / 4; f2 += (l - f2) / 16; f3 += (l - f3) / 128; f4 += (l - f4) / 1000
    end
    out
end
