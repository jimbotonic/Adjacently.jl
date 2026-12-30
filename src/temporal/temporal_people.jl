# Known people outside the candidate lists: drawn from cells (recency octave x activity class). A cell's weight is its number of
# people times a learned rate; inside a cell people are equally likely. One Fenwick tree per class over the slots of a
# recency list; slots are compacted when they run out, so memory follows the number of people, not of events.
const PC_A = 6; const PC_N = PC_A * PC_A; const PC_K = 32
mutable struct People
    cap::Int; T::Int; tot::Int; tr::Matrix{Int32}; at::Vector{Int64}; cl::Vector{UInt8}; pos::Dict{Int64,Int}
    A::Dict{Int64,Matrix{Float64}}; B::Dict{Int64,Matrix{Float64}}; C::Dict{Int64,Matrix{Float64}}     # weights and squared gradients
    n::Matrix{Int}; cum::Matrix{Int}; p::Vector{Float64}; acc::Vector{Int}
end
People() = People(1024, 0, 0, zeros(Int32, PC_N, 1024), fill(DEAD, 1024), zeros(UInt8, 1024), Dict{Int64,Int}(),
    Dict{Int64,Matrix{Float64}}(), Dict{Int64,Matrix{Float64}}(), Dict{Int64,Matrix{Float64}}(), zeros(Int, PC_N, PC_K), zeros(Int, PC_N, PC_K + 1), zeros(PC_N * PC_K), zeros(Int, PC_N))
@inline pc_class(o::Int, i::Int) = min(blen(o), PC_A - 1) * PC_A + min(blen(i), PC_A - 1) + 1
@inline function pc_add!(P::People, i::Int, c::Int, d::Int32)
    @inbounds while i <= P.cap
        P.tr[c, i] += d; i += i & -i
    end
end
function pc_compact!(P::People)
    live = [(P.at[i], P.cl[i]) for i in 1:P.T if P.at[i] != DEAD]
    P.cap = max(1024, nextpow(2, 2 * length(live) + 2)); P.tr = zeros(Int32, PC_N, P.cap); P.at = fill(DEAD, P.cap); P.cl = zeros(UInt8, P.cap)
    for (i, (x, c)) in enumerate(live)
        P.at[i] = x; P.cl[i] = c; P.pos[x] = i; P.tr[c, i] += 1
    end
    for i in 1:P.cap
        j = i + (i & -i)
        j <= P.cap && for c in 1:PC_N; @inbounds P.tr[c, j] += P.tr[c, i]; end
    end
    P.T = length(live)
end
function pc_touch!(P::People, x::Int64, c::Int)
    P.T == P.cap && pc_compact!(P)
    p = get(P.pos, x, 0)
    p != 0 ? (pc_add!(P, p, Int(P.cl[p]), Int32(-1)); P.at[p] = DEAD) : (P.tot += 1)
    P.T += 1; P.pos[x] = P.T; P.at[P.T] = x; P.cl[P.T] = c; pc_add!(P, P.T, c, Int32(1))
end
# per class, people among the k oldest (all classes together): walks down the trees; returns the last slot included
function pc_oldest!(P::People, k::Int, acc::AbstractVector{Int})
    fill!(acc, 0); q = 0; step = P.cap; tr = P.tr
    @inbounds while step > 0
        r = q + step
        if r <= P.cap
            s = 0
            @simd for c in 1:PC_N; s += tr[c, r]; end
            if s <= k
                q = r; k -= s
                @simd for c in 1:PC_N; acc[c] += tr[c, r]; end
            end
        end
        step >>= 1
    end
end
function pc_cells!(P::People)                 # people per class and recency octave: ranks 2^j-1 .. 2^(j+1)-2
    J = blen(P.tot); cum = P.cum
    for j in 0:J
        pc_oldest!(P, max(0, P.tot - ((1 << j) - 1)), view(cum, :, j + 1))
    end
    @inbounds for j in 1:J, c in 1:PC_N
        P.n[c, j] = cum[c, j] - cum[c, j+1]
    end
    J
end
# the m-th person (0-based, oldest first) of class c after the first `skip` of that class; and the rank of a slot within its class
@inline function pc_before(P::People, c::Int, i::Int)
    s = 0
    @inbounds while i > 0
        s += P.tr[c, i]; i -= i & -i
    end
    s
end
function pc_select(P::People, c::Int, k::Int)    # k 1-based
    q = 0; step = P.cap
    @inbounds while step > 0
        r = q + step
        if r <= P.cap && P.tr[c, r] < k
            q = r; k -= P.tr[c, r]
        end
        step >>= 1
    end
    P.at[q+1]
end
# uniform choice among n
function unifp(io::Coder, n::Int, x::Int)::Int
    n == 1 && return 0
    if io.mode == IDEAL
        io.cost += log2(n)
    elseif io.mode == RCENC
        rc_code!(io, Int64(x), Int64(1), Int64(n))
    else
        x = Int(rc_target!(io, Int64(n))); rc_consume!(io, Int64(x), Int64(1), Int64(n))
    end
    x
end
const PC_LR = 0.1
function pc_code!(P::People, io::Coder, ctx::Int64, v::Int64)
    J = pc_cells!(P); n = P.n; p = P.p; m = PC_N * J
    A = get!(() -> (a = zeros(2, PC_K); for k in 1:PC_K; a[1, k] = -(k - 1) * log(2.0); end; a), P.A, ctx)
    B = get!(() -> zeros(2, PC_N), P.B, ctx); C = get!(() -> zeros(2, PC_N * PC_K), P.C, ctx)
    s = 0.0
    @inbounds for j in 1:J, c in 1:PC_N
        i = (j - 1) * PC_N + c; q = n[c, j]
        p[i] = q == 0 ? 0.0 : q * exp(A[1, j] + B[1, c] + C[1, i]); s += p[i]
    end
    @inbounds for i in 1:m; p[i] /= s; end
    cell = 0; idx = 0
    if io.enc
        sl = P.pos[v]; c = Int(P.cl[sl]); b = pc_before(P, c, sl)          # position 1.. within the class, oldest first
        j = 1
        while b <= P.cum[c, j+1]; j += 1; end
        cell = (j - 1) * PC_N + c; idx = b - P.cum[c, j+1] - 1
    end
    cell = catp(io, p, m, cell - 1) + 1
    j = (cell - 1) ÷ PC_N + 1; c = (cell - 1) % PC_N + 1
    idx = unifp(io, n[c, j], idx)
    @inbounds for jj in 1:J                    # learn: AdaGrad on the three weight families
        g = jj == j ? 1.0 : 0.0
        for cc in 1:PC_N; g -= p[(jj-1)*PC_N+cc]; end
        A[2, jj] += g * g; A[1, jj] += PC_LR * g / sqrt(A[2, jj] + 1)
    end
    @inbounds for cc in 1:PC_N
        g = cc == c ? 1.0 : 0.0
        for jj in 1:J; g -= p[(jj-1)*PC_N+cc]; end
        g == 0 && continue
        B[2, cc] += g * g; B[1, cc] += PC_LR * g / sqrt(B[2, cc] + 1)
    end
    @inbounds for i in 1:m
        g = (i == cell ? 1.0 : 0.0) - p[i]
        g == 0 && continue
        C[2, i] += g * g; C[1, i] += 0.5 * PC_LR * g / sqrt(C[2, i] + 1)
    end
    return io.enc ? v : pc_select(P, c, P.cum[c, j+1] + idx + 1)
end
