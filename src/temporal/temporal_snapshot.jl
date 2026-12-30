# Snapshots: a timestamp that holds a whole network (for example everything recorded before a site began to log
# dates) has no order in time to exploit. It is stored as a static graph with the candidate coder of `Compression`,
# outside the event stream, when that is measured to be smaller.

const A_snid = sa("snid"); const A_snmu = sa("snmu")

# Stored form: varint edges, varint people, flags (bit 0: rows are recipients, bit 1: repeated events, bit 2: graph coded by
# common neighbours, temporal_triangles.jl), varint bytes of the first part, the first part (ids as adaptive gaps, the
# repeat counts and, with bit 2, which way each edge points), then the graph.
function snapshot_bytes(grps::Vector{Grp})
    ids = Int64[]
    for g in grps
        push!(ids, g.u); append!(ids, g.recs)
    end
    sort!(ids); unique!(ids); n = length(ids); ix = Dict(x => UInt32(k) for (k, x) in enumerate(ids))
    rows = [UInt32[] for _ in 1:n]; back = [UInt32[] for _ in 1:n]; m = 0
    for g in grps, v in g.recs            # groups by sender and recipients in id order: all rows come out sorted
        push!(rows[ix[g.u]], ix[v]); push!(back[ix[v]], ix[g.u]); m += 1
    end
    a = Threads.@spawn cand_encode(rows); c = Threads.@spawn triangle_bytes(rows, back); b = cand_encode(back); a = fetch(a); tw = fetch(c)
    tri = tw !== nothing && length(tw[1]) + length(tw[2]) < min(length(a), length(b))
    rep = any(c > 1 for g in grps for c in g.cnts)
    io = Coder(RCENC); dict_ids(io, n, ids)
    if rep
        M = MM(); p = Int64(0)
        for g in grps, c in g.cnts
            p = muint(M, io, (A_snmu, bk(p)), Int64(c - 1))
        end
    end
    h = rc_finish!(io); out = UInt8[]
    if tri
        tr, way = tw
        put_varint!(out, m); put_varint!(out, n); push!(out, UInt8(rep) << 1 | 0x04); put_varint!(out, length(h))
        append!(out, h); put_varint!(out, length(way)); append!(out, way); return append!(out, tr)
    end
    put_varint!(out, m); put_varint!(out, n); push!(out, UInt8(length(b) < length(a)) | UInt8(rep) << 1); put_varint!(out, length(h))
    append!(out, h); append!(out, length(b) < length(a) ? b : a)
end

# undirected graph by common neighbours, and for every edge its directions: 0 = from the smaller id, 1 = from the larger, 2 = both
const A_tgd = sa("tgd"); const TG_MAX = 20_000_000_000
function triangle_bytes(rows::Vector{Vector{UInt32}}, back::Vector{Vector{UInt32}})
    n = length(rows); up = Vector{Vector{UInt32}}(undef, n); io = Coder(RCENC); M = MM(); p = 0; loops = UInt32[]
    for u in 1:n
        a = rows[u]; b = back[u]; Base.insorted(UInt32(u), a) && push!(loops, UInt32(u))
        up[u] = sort!(unique!(vcat(filter(>(u), a), filter(>(u), b))))
    end
    dg = zeros(Int, n)
    for u in 1:n; dg[u] += length(up[u]); for v in up[u]; dg[v] += 1; end; end
    sum(d -> d * d, dg; init=0) > TG_MAX && return nothing
    muint(M, io, A_tgx, Int64(length(loops))); q = Int64(0)
    for u in loops; muint(M, io, A_tgg, Int64(u) - q - 1); q = Int64(u); end
    for u in 1:n, v in up[u]
        x = Base.insorted(v, rows[u]); y = Base.insorted(v, back[u]); d = x && y ? 2 : y ? 1 : 0
        p = tg_way!(M, io, p, d)
    end
    w = copy(rc_finish!(io)); io = Coder(RCENC); triangle_rows!(io, n, up)
    return copy(rc_finish!(io)), w
end
function tg_way!(M::MM, io::Coder, p::Int, d::Int)                # p: the last three answers
    b = mbit(M, io, (A_tgd, Int64(1)), (p,), Int(d == 2))
    d = b == 1 ? 2 : mbit(M, io, (A_tgd, Int64(2)), (p,), Int(d == 1))
    (p * 3 + d) % 27
end
function triangle_unpack(b::Vector{UInt8}, n::Int)
    nw, pos = get_varint(b, 1); pos + nw - 1 <= length(b) || throw(ArgumentError("truncated snapshot"))
    up = triangle_rows!(Coder(RCDEC; data=b[pos+nw:end]), n, Vector{UInt32}[]); io = Coder(RCDEC; data=b[pos:pos+nw-1]); M = MM()
    rows = [UInt32[] for _ in 1:n]; nl = muint(M, io, A_tgx, Int64(0)); q = Int64(0); p = 0
    for _ in 1:nl
        q += 1 + muint(M, io, A_tgg, Int64(0)); q <= n || throw(ArgumentError("damaged snapshot")); push!(rows[q], UInt32(q))
    end
    for u in 1:n, v in up[u]
        p = tg_way!(M, io, p, 0); d = p % 3
        d != 1 && push!(rows[u], v); d != 0 && push!(rows[v], UInt32(u))
    end
    foreach(sort!, rows); rows
end

function snapshot_groups(b::Vector{UInt8})
    m, pos = get_varint(b, 1); n, pos = get_varint(b, pos)
    pos <= length(b) || throw(ArgumentError("truncated snapshot"))
    fl = b[pos]; nh, pos = get_varint(b, pos + 1)
    pos + nh - 1 <= length(b) || throw(ArgumentError("truncated snapshot"))
    io = Coder(RCDEC; data=b[pos:pos+nh-1]); ids = dict_ids(io, Int(n), Int64[])
    rows = fl & 4 != 0 ? triangle_unpack(b[pos+nh:end], Int(n)) : cand_decode(b[pos+nh:end], Int(n))
    if fl & 1 != 0
        back = rows; rows = [UInt32[] for _ in 1:n]
        for v in 1:Int(n), u in back[v]
            push!(rows[u], UInt32(v))
        end
    end
    sum(length, rows; init=0) == m || throw(ArgumentError("damaged snapshot"))
    M = MM(); p = Int64(0); grps = Grp[]
    for u in 1:Int(n)
        isempty(rows[u]) && continue
        c = ones(Int64, length(rows[u]))
        if fl & 2 != 0
            for j in eachindex(c)
                p = muint(M, io, (A_snmu, bk(p)), Int64(0)); c[j] = p + 1
            end
        end
        push!(grps, Grp(ids[u], Int64[ids[v] for v in rows[u]], c))
    end
    grps
end

snapshot_events(t::Int64, grps::Vector{Grp}) = NTuple{3,Int64}[(t, g.u, v) for g in grps for (v, c) in zip(g.recs, g.cnts) for _ in 1:c]

# Which timestamps to store as snapshots. Only timestamps with SNAP_MIN events or more are considered. Up to
# SNAP_SAMPLES of them are coded both ways: as a static graph, and by the sender-first coder after the SNAP_CONTEXT
# events before them. With more candidates than samples, the samples decide for all. Of a very large timestamp the event
# coder codes only SNAP_PART events from the middle, whose cost per event stands for the rest.
const SNAP_MIN = 20_000
const SNAP_SAMPLES = 3
const SNAP_CONTEXT = 50_000
const SNAP_PART = 100_000
sf_cost(ev::Vector{NTuple{3,Int64}}, np::Int) = (io = Coder(IDEAL); sender_first!(io, frames_of(ev); np=np); io.cost)
function choose_snapshots(ev::Vector{NTuple{3,Int64}}, np::Int)
    big = UnitRange{Int}[]; i = 1; n = length(ev)
    while i <= n
        j = searchsortedlast(ev, (ev[i][1], typemax(Int64), typemax(Int64)))
        j - i + 1 >= SNAP_MIN && push!(big, i:j)
        i = j + 1
    end
    out = Dict{Int64,Vector{UInt8}}(); isempty(big) && return out
    pick = unique(round.(Int, range(1, length(big), length=min(SNAP_SAMPLES, length(big)))))
    jobs = map(pick) do k
        r = big[k]; L = length(r); c = max(1, first(r) - SNAP_CONTEXT):first(r)-1
        L > SNAP_PART && return (Threads.@spawn(snapshot_bytes(frames_of(ev[r])[1][2])), Threads.@spawn(sf_cost(ev[(m = first(r) + (L - SNAP_PART) ÷ 2; m:m+SNAP_PART-1)], np) * L / SNAP_PART), Threads.@spawn(0.0))
        (Threads.@spawn(snapshot_bytes(frames_of(ev[r])[1][2])), Threads.@spawn(sf_cost(ev[first(c):last(r)], np)), Threads.@spawn(isempty(c) ? 0.0 : sf_cost(ev[c], np)))
    end
    save = [(b = fetch(a); (b, fetch(w) - fetch(c) - 8 * length(b))) for (a, w, c) in jobs]
    if length(pick) == length(big)
        for (k, (b, x)) in enumerate(save)
            x > 0 && (out[ev[first(big[k])][1]] = b)
        end
    elseif sum(x[2] for x in save) > 0
        done = Dict(k => x[1] for (k, x) in zip(pick, save))
        for (k, r) in enumerate(big)
            out[ev[first(r)][1]] = haskey(done, k) ? done[k] : snapshot_bytes(frames_of(ev[r])[1][2])
        end
    end
    return out
end

# snapshots in front of a stream: varint count, then per snapshot varint timestamp, varint bytes, the snapshot
function put_snapshots!(out::Vector{UInt8}, snaps::Vector{Pair{Int64,Vector{UInt8}}})
    put_varint!(out, length(snaps))
    for (t, b) in snaps
        put_varint!(out, t); put_varint!(out, length(b)); append!(out, b)
    end
    out
end
function get_snapshots(b::Vector{UInt8})
    k, pos = get_varint(b, 1); ev = NTuple{3,Int64}[]
    for _ in 1:k
        t, pos = get_varint(b, pos); nb, pos = get_varint(b, pos)
        pos + nb - 1 <= length(b) || throw(ArgumentError("truncated snapshot"))
        append!(ev, snapshot_events(t, snapshot_groups(b[pos:pos+nb-1]))); pos += nb
    end
    ev, pos
end
