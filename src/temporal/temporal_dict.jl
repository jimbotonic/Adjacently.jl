# Dictionary of recurring pairs for random-access files: the undirected pairs that exchange single-recipient
# messages in at least two time blocks. It is stored once; every block stays decodable on its own and uses the
# dictionary only as an extra candidate source for pairs it has not seen yet.

struct PairDict
    adj::Dict{Int64,Vector{Int64}}      # neighbours, by decreasing dictionary degree (ties: smaller id)
    order::Vector{Int64}                # people in the dictionary, by decreasing degree (ties: smaller id)
    pairs::Set{Int64}                   # pkey(smaller id, larger id)
end
const NODICT = PairDict(Dict{Int64,Vector{Int64}}(), Int64[], Set{Int64}())

function PairDict(pairs::Vector{Int64})
    adj = Dict{Int64,Vector{Int64}}()
    for q in pairs
        a = pk_a(q); b = pk_b(q)
        push!(getl(adj, a), b); push!(getl(adj, b), a)
    end
    deg = Dict(x => length(L) for (x, L) in adj)
    for L in values(adj)
        sort!(L, by=y -> (-deg[y], y))
    end
    PairDict(adj, sort!(collect(keys(adj)), by=x -> (-deg[x], x)), Set(pairs))
end

# use of the dictionary inside one block
mutable struct DictUse
    on::Bool; D::PairDict
    left::Dict{Int64,Int}               # person -> dictionary pairs not used in this block yet
    live::Vector{Int64}                 # people with left > 0 (refreshed every 256 look-ups)
    calls::Int
end
DictUse(D::PairDict) = DictUse(!isempty(D.order), D, Dict(x => length(L) for (x, L) in D.adj), copy(D.order), 0)

function dict_senders!(d::DictUse)
    d.calls += 1
    d.calls % 256 == 0 && filter!(x -> d.left[x] > 0, d.live)
    d.live
end
function dict_used!(d::DictUse, q::Int64)
    (d.on && q in d.D.pairs) || return
    d.left[pk_a(q)] -= 1; d.left[pk_b(q)] -= 1
    return
end

# pairs coded as single-recipient messages, one entry per first use in the block, in time order
function first_uses(events::Vector{NTuple{3,Int64}})
    seen = Set{Int64}(); out = Int64[]
    for (_, grps) in frames_of(events), g in grps
        (length(g.recs) == 1 && g.recs[1] != g.u) || continue
        q = pkey(min(g.u, g.recs[1]), max(g.u, g.recs[1]))
        q in seen || (push!(seen, q); push!(out, q))
    end
    out
end

# sorted pairs used in two or more blocks; `uses` holds first_uses of every block
function recurring_pairs(uses::Vector{Vector{Int64}})
    all = sort!(reduce(vcat, uses; init=Int64[])); out = Int64[]
    for i in 2:length(all)
        all[i] == all[i-1] && (isempty(out) || out[end] != all[i]) && push!(out, all[i])
    end
    out
end

# Stored form: varint pairs, varint people, varint id bytes, ids (adaptive gaps), then the graph of pairs
# smaller id -> larger id, coded with the candidate coder of `Compression`.
function dict_ids(io::Coder, n::Int, ids::Vector{Int64})
    M = MM(); out = Int64[]; prev = Int64(-1); pg = Int64(0)
    for k in 1:n
        g = muint(M, io, (A_did, bk(pg)), io.enc ? ids[k] - prev - 1 : Int64(0))
        prev += g + 1; pg = g; push!(out, prev)
    end
    out
end
function dict_bytes(pairs::Vector{Int64})
    ids = sort!(unique!(vcat(pk_a.(pairs), pk_b.(pairs)))); n = length(ids)
    ix = Dict(x => UInt32(k) for (k, x) in enumerate(ids))
    rows = [UInt32[] for _ in 1:n]
    for q in pairs                      # pairs are sorted, so every row is sorted
        push!(rows[ix[pk_a(q)]], ix[pk_b(q)])
    end
    io = Coder(RCENC); dict_ids(io, n, ids); idb = rc_finish!(io)
    out = UInt8[]
    put_varint!(out, length(pairs)); put_varint!(out, n); put_varint!(out, length(idb))
    append!(out, idb); append!(out, cand_encode(rows))
end
function dict_pairs(b::Vector{UInt8})
    np, pos = get_varint(b, 1); n, pos = get_varint(b, pos); nid, pos = get_varint(b, pos)
    pos + nid - 1 <= length(b) || throw(ArgumentError("truncated dictionary"))
    ids = dict_ids(Coder(RCDEC; data=b[pos:pos+nid-1]), Int(n), Int64[])
    rows = cand_decode(b[pos+nid:end], Int(n))
    pairs = Int64[pkey(ids[a], ids[b]) for a in 1:Int(n) for b in rows[a]]
    length(pairs) == np || throw(ArgumentError("damaged dictionary"))
    pairs
end

# Expected saving in bits from giving the blocks the dictionary. Up to DICT_SAMPLES blocks spread over the file
# (the first block only if it is needed) are coded with and without it, at most DICT_SLICE events each, which gives
# the saving per first use of a dictionary pair. That saving shrinks as a block learns its own people and pairs, so
# for blocks longer than the sample it is extrapolated with the decline seen between half a sample and all of it.
const DICT_SAMPLES = 4
const DICT_SLICE = 10_000
function dict_saving(blocks::Vector{Vector{NTuple{3,Int64}}}, uses::Vector{Vector{Int64}}, D::PairDict, np::Int)
    nb = length(blocks); m = min(DICT_SAMPLES, nb); lo = nb > m ? 2 : 1
    ks = unique!([lo + div((2j - 1) * (nb - lo + 1), 2m) for j in 1:m])
    parts = [first(cut_blocks(blocks[k], DICT_SLICE)) for k in ks]
    halves = [first(cut_blocks(p, max(1, length(p) ÷ 2))) for p in parts]
    cost = zeros(2, 2, length(ks))                       # (half, whole) x (without, with) x sample
    Threads.@threads :dynamic for c in 1:2*length(ks)
        i, j = (c - 1) % 2 + 1, (c - 1) ÷ 2 + 1
        cost[1, i, j], cost[2, i, j] = stream_cost(parts[j], np, i == 1 ? NODICT : D, length(halves[j]))
    end
    hits(L) = count(in(D.pairs), L)
    rate(h, ps) = (n = sum(hits(first_uses(p)) for p in ps); n == 0 ? 0.0 : (sum(cost[h, 1, :]) - sum(cost[h, 2, :])) / n)
    rh = rate(1, halves); r = rate(2, parts)
    r <= 0 && return 0.0
    decline = rh > 0 ? clamp(r / rh, 0.5, 1.0) : 1.0     # per doubling of the length
    len = sum(length, parts) / length(parts)
    return sum(hits(uses[k]) * r * decline^max(0.0, log2(length(blocks[k]) / len)) for k in 1:nb if !isempty(uses[k]); init=0.0)
end
