# File container: a small header naming the settings, then either one adaptive stream or independent time blocks
# with an index (random access by time window).
#
#   bytes 1-2  "TC"            magic
#   byte  3    format version  (12; versions 1 to 11 came from earlier models and are not readable here)
#   byte  4    flags           bit 0: blocks (random access), bit 1: pair dictionary, bit 2: sender-first coder,
#                              bit 3: every stream starts with its snapshots (temporal_snapshot.jl),
#                              bit 4: the sender-first coder ran with the two sides swapped
#   varint     candidates      pair candidates kept by the pair models
#   dictionary:     varint bytes, then the dictionary (temporal_dict.jl)
#   single stream:  the range-coded stream
#   blocks:         varint block count, then per block: varint events, varint first timestamp,
#                   varint (last - first timestamp), varint stream bytes; then the block streams in order

const DEFAULT_CANDIDATES = 1024
const MIN_CANDIDATES = 16
const MAX_CANDIDATES = 1 << 16
const DEFAULT_BLOCK_EVENTS = 10_000
const FORMAT_VERSION = 0x0c
const F_BLOCKS = 0x01
const F_DICT = 0x02
const F_SENDER = 0x04
const F_SNAP = 0x08
const F_SWAP = 0x10

function put_varint!(b::Vector{UInt8}, x::Integer)
    x >= 0 || throw(ArgumentError("varint needs x >= 0"))
    y = UInt64(x)
    while y >= 0x80
        push!(b, UInt8(y & 0x7f) | 0x80); y >>= 7
    end
    push!(b, UInt8(y))
end
function get_varint(b::Vector{UInt8}, pos::Int)
    y = UInt64(0); sh = 0
    while true
        pos <= length(b) || throw(ArgumentError("truncated file"))
        c = b[pos]; pos += 1
        y |= UInt64(c & 0x7f) << sh
        c < 0x80 && return Int64(y), pos
        sh += 7
        sh < 64 || throw(ArgumentError("bad varint"))
    end
end

struct BlockIndex
    events::Int; tmin::Int64; tmax::Int64; offset::Int; nbytes::Int
end

# cut sorted events into blocks of about B events; a timestamp never spans two blocks
function cut_blocks(ev::Vector{NTuple{3,Int64}}, B::Int)
    n = length(ev); cuts = [1]
    while true
        i = cuts[end] + B
        i > n && break
        while i <= n && ev[i][1] == ev[i-1][1]
            i += 1
        end
        i > n && break
        push!(cuts, i)
    end
    [ev[cuts[k]:(k < length(cuts) ? cuts[k+1] - 1 : n)] for k in eachindex(cuts)]
end

"""
    encode_events(events; candidates=1024, model=:auto, random_access=false, block_events=10_000, dictionary=:auto) -> Vector{UInt8}

Compress a list of `(t, u, v)` events (non-negative integers, ids below 2^31).

- `candidates`: number of recent pairs the pair models rank (more is slower and usually slightly smaller).
- `model`: `:pair` predicts who talks to whom as a pair (messages, replies); `:sender` codes the senders of a timestamp
  in id order, then the recipients given the sender (daily records, course or purchase logs). `:auto` runs both and keeps
  the smaller result, stopping one early when it is clearly behind (with `random_access`: judged on a few short samples).
- `snapshots`: with `:auto`, a timestamp of 20,000 events or more is stored as a static graph when a trial shows that
  to be smaller; `:off` keeps every event in the stream.
- `random_access=true`: cut the events into independent time blocks of about `block_events` events, coded in
  parallel threads, with an index; `decode_window` then decodes only the blocks a time window needs.
- `dictionary` (random access with the pair coder only): store the pairs that recur across blocks once, for use by all blocks.
  `:on`, `:off`, or `:auto`, which codes a few short samples both ways and keeps the dictionary only when the
  expected saving exceeds its size.
"""
function encode_events(events::Vector{NTuple{3,Int64}}; candidates::Integer=DEFAULT_CANDIDATES, model::Symbol=:auto,
                       random_access::Bool=false, block_events::Integer=DEFAULT_BLOCK_EVENTS, dictionary::Symbol=:auto,
                       snapshots::Symbol=:auto)
    check_events(events); np = check_candidates(candidates)
    block_events >= 1 || throw(ArgumentError("block_events must be >= 1"))
    dictionary in (:auto, :on, :off) || throw(ArgumentError("dictionary must be :auto, :on or :off"))
    model in (:auto, :pair, :sender) || throw(ArgumentError("model must be :auto, :pair or :sender"))
    dictionary == :on && !random_access && throw(ArgumentError("the pair dictionary needs random_access=true"))
    dictionary == :on && model == :sender && throw(ArgumentError("the pair dictionary needs the pair coder"))
    snapshots in (:auto, :off) || throw(ArgumentError("snapshots must be :auto or :off"))
    ev = sort(events)
    snaps = snapshots == :auto ? choose_snapshots(ev, np) : Dict{Int64,Vector{UInt8}}()
    rest(x) = isempty(snaps) ? x : filter(e -> !haskey(snaps, e[1]), x)
    evr = rest(ev)
    raced = nothing; sw = model != :pair && dictionary != :on && swap_pays(evr, np); evs = sw ? swapped(evr) : evr
    if model == :auto && !random_access && !isempty(evr)
        raced, sf, _ = race_streams(evr, np, evs)
    else
        sf = model == :sender || (model == :auto && dictionary != :on && sender_first_pays(evr, np, Int(block_events), evs))
    end
    sw &= sf
    fl = (sf ? F_SENDER : 0x00) | (sw ? F_SWAP : 0x00) | (isempty(snaps) ? 0x00 : F_SNAP)
    if !random_access
        out = UInt8[0x54, 0x43, FORMAT_VERSION, fl]
        put_varint!(out, np)
        isempty(snaps) || put_snapshots!(out, sort!(collect(snaps), by=first))
        return append!(out, raced === nothing ? encode_stream(sw ? evs : evr, np, NODICT, sf) : raced)
    end
    blocks = cut_blocks(ev, Int(block_events))
    brest = map(rest, blocks)
    dict, db = dictionary == :off || sf ? (NODICT, UInt8[]) : choose_dict(brest, np, dictionary == :auto)
    streams = Vector{Vector{UInt8}}(undef, length(blocks))
    Threads.@threads :dynamic for k in eachindex(blocks)
        st = encode_stream(sw ? swapped(brest[k]) : brest[k], np, dict, sf)
        streams[k] = isempty(snaps) ? st : append!(put_snapshots!(UInt8[], sort!([p for p in snaps if blocks[k][1][1] <= p[1] <= blocks[k][end][1]], by=first)), st)
    end
    out = UInt8[0x54, 0x43, FORMAT_VERSION, fl | F_BLOCKS | (isempty(db) ? 0x00 : F_DICT)]
    put_varint!(out, np)
    if !isempty(db)
        put_varint!(out, length(db)); append!(out, db)
    end
    put_varint!(out, length(blocks))
    for (k, bl) in enumerate(blocks)
        put_varint!(out, length(bl))
        if isempty(bl)
            put_varint!(out, 0); put_varint!(out, 0)
        else
            put_varint!(out, bl[1][1]); put_varint!(out, bl[end][1] - bl[1][1])
        end
        put_varint!(out, length(streams[k]))
    end
    for st in streams
        append!(out, st)
    end
    return out
end

# The sender-first coder can also code the second column first, then the first one given it: better when people stay on
# one item and link several others to it. Decided on short samples coded both ways.
const SWAP_SLICE = 25_000
const SWAP_GAIN = 0.005
swapped(ev::Vector{NTuple{3,Int64}}) = sort!(NTuple{3,Int64}[(t, v, u) for (t, u, v) in ev])
function swap_pays(ev::Vector{NTuple{3,Int64}}, np::Int)
    n = length(ev); n == 0 && return false
    parts = n <= 2SWAP_SLICE ? [ev] : [ev[a:a+SWAP_SLICE-1] for a in (1 + (n - SWAP_SLICE) ÷ 3, 1 + 2 * (n - SWAP_SLICE) ÷ 3)]
    a = [Threads.@spawn(sf_cost(p, np)) for p in parts]; b = [Threads.@spawn(sf_cost(swapped(p), np)) for p in parts]
    sum(fetch.(b)) < (1 - SWAP_GAIN) * sum(fetch.(a))
end

# Which coder is cheaper. Whole stream: both code it (two threads), and one that is clearly behind stops early.
const RACE_MIN = 60_000                      # events before a coder may be stopped
const RACE_LONG = 2_000_000                  # events after which only one coder goes on, to bound the memory
const RACE_BEHIND = (0.10, 0.05, 0.03)       # how far behind it must be: before a quarter, before half, and after half of the events
function race_meet!(io::Coder, nev::Int)
    R = io.race; me = io.lane; other = 3 - me
    k = min(nev * RACE_STEPS ÷ R.n, RACE_STEPS); c = io.cost
    lost = lock(R.lock) do
        for q in R.done[me]+1:k
            R.cost[me, q] = c; R.done[me] = q; notify(R.lock)
            while R.done[other] < q && !R.lost[other]
                wait(R.lock)
            end
            R.lost[other] && (io.next = typemax(Int); return false)
            nev * RACE_STEPS >= q * R.n || continue
            a = R.cost[me, q]; b = R.cost[other, q]; h = q ÷ 2
            a2 = a - (h > 0 ? R.cost[me, h] : 0.0); b2 = b - (h > 0 ? R.cost[other, h] : 0.0)
            if nev >= RACE_LONG             # the higher cost projected to the end, at the rate since half way, stops
                pa = a + a2 / (q - h) * (RACE_STEPS - q); pb = b + b2 / (q - h) * (RACE_STEPS - q)
                (pa > pb || (pa == pb && me == 2)) && (R.lost[me] = true; notify(R.lock); return true)
                continue
            end
            lim = 1 + RACE_BEHIND[4q < RACE_STEPS ? 1 : 2q < RACE_STEPS ? 2 : 3]
            if q * R.n >= RACE_MIN * RACE_STEPS && a > lim * b && a2 > lim * b2
                R.lost[me] = true; notify(R.lock); return true
            end
        end
        io.next = k >= RACE_STEPS ? typemax(Int) : ((k + 1) * R.n + RACE_STEPS - 1) ÷ RACE_STEPS
        return false
    end
    lost && throw(RaceLost())
    nothing
end
function race_streams(ev::Vector{NTuple{3,Int64}}, np::Int, evs::Vector{NTuple{3,Int64}}=ev)       # evs: what the sender-first coder codes
    R = Race(length(ev)); fr = frames_of(ev); frs = evs === ev ? fr : frames_of(evs)
    run(i) = try
        io = Coder(RCENC); io.race = R; io.lane = i; io.next = (R.n + RACE_STEPS - 1) ÷ RACE_STEPS
        i == 1 ? E20!(io, fr; np=np) : sender_first!(io, frs; np=np)
        copy(rc_finish!(io))
    catch e
        e isa RaceLost || rethrow()
        nothing
    finally
        lock(R.lock) do             # nobody may wait for a coder that has ended
            R.done[i] < RACE_STEPS && (R.lost[i] = true); notify(R.lock)
        end
    end
    a = Threads.@spawn run(1); b = Threads.@spawn run(2)
    x = fetch(a); y = fetch(b)
    sf = x === nothing || (y !== nothing && length(y) < length(x))
    return sf ? y : x, sf, R
end
# Blocks: samples of one block's length, where only the second half of a long sample counts, when both coders have warmed up.
const MODEL_SAMPLES = 3
const MODEL_SLICE = 40_000
function sender_first_pays(ev::Vector{NTuple{3,Int64}}, np::Int, len::Int, evs::Vector{NTuple{3,Int64}}=ev)
    n = length(ev)
    n == 0 && return false
    cut(a, m) = first(cut_blocks(ev[a:end], m)); sw = evs !== ev
    m = min(MODEL_SLICE, len, n); w = 1 < m < len
    parts = Vector{NTuple{3,Int64}}[]; warm = Bool[]
    for j in 1:(m == n ? 1 : MODEL_SAMPLES)
        a = 1 + div((j - 1) * (n - m), MODEL_SAMPLES - 1)
        push!(parts, cut(a, m)); push!(warm, false)
        w && (push!(parts, cut(a, m ÷ 2)); push!(warm, true))
    end
    cost = zeros(2, length(parts))
    Threads.@threads :dynamic for c in 1:length(cost)
        i, j = (c - 1) % 2 + 1, (c - 1) ÷ 2 + 1
        cost[i, j] = (warm[j] ? -1 : 1) * (i == 1 ? stream_cost(parts[j], np, NODICT)[2] : sf_cost(sw ? swapped(parts[j]) : parts[j], np))
    end
    return sum(cost[2, :]) < sum(cost[1, :])
end

# the dictionary and its stored form; empty when there is nothing to store or (auto) when it would not pay
function choose_dict(blocks::Vector{Vector{NTuple{3,Int64}}}, np::Int, auto::Bool)
    uses = [first_uses(b) for b in blocks]; pairs = recurring_pairs(uses)
    isempty(pairs) && return NODICT, UInt8[]
    D = PairDict(pairs); db = dict_bytes(pairs)
    auto && dict_saving(blocks, uses, D, np) <= 8 * length(db) && return NODICT, UInt8[]
    return D, db
end

function read_header(bytes::Vector{UInt8})
    (length(bytes) >= 5 && bytes[1] == 0x54 && bytes[2] == 0x43) || throw(ArgumentError("not a TemporalCodec file"))
    flags = bytes[4]
    bytes[3] == FORMAT_VERSION || throw(ArgumentError("format version $(bytes[3]) is not supported (this codec reads version $FORMAT_VERSION); decode the file with the codec version that wrote it"))
    (flags < 0x20 && flags & (F_SENDER | F_SWAP) != F_SWAP && (flags & F_DICT == 0 || flags & (F_BLOCKS | F_SENDER) == F_BLOCKS)) || throw(ArgumentError("unsupported flags $flags"))
    np, pos = get_varint(bytes, 5)
    check_candidates(np)
    if flags & F_BLOCKS == 0
        return np, false, BlockIndex[], pos, 1:0
    end
    dr = 1:0
    if flags & F_DICT != 0
        nd, pos = get_varint(bytes, pos)
        pos + nd - 1 <= length(bytes) || throw(ArgumentError("truncated file"))
        dr = pos:pos+Int(nd)-1; pos += Int(nd)
    end
    nb, pos = get_varint(bytes, pos)
    raw = NTuple{4,Int64}[]
    for _ in 1:nb
        e, pos = get_varint(bytes, pos); t0, pos = get_varint(bytes, pos)
        dt, pos = get_varint(bytes, pos); nbt, pos = get_varint(bytes, pos)
        push!(raw, (e, t0, t0 + dt, nbt))
    end
    idx = BlockIndex[]; off = pos
    for (e, t0, t1, nbt) in raw
        push!(idx, BlockIndex(e, t0, t1, off, nbt)); off += nbt
    end
    off - 1 == length(bytes) || throw(ArgumentError("block sizes do not match the file length"))
    return np, true, idx, pos, dr
end

is_sf(bytes::Vector{UInt8}) = bytes[4] & F_SENDER != 0

# events of one stream, including the snapshots in front of it
function decode_part(b::Vector{UInt8}, np::Int, dict::PairDict, flags::UInt8)
    ev, pos = flags & F_SNAP == 0 ? (NTuple{3,Int64}[], 1) : get_snapshots(b)
    out = decode_stream(pos == 1 ? b : b[pos:end], np, dict, flags & F_SENDER != 0); flags & F_SWAP == 0 || (out = swapped(out))
    return isempty(ev) ? out : sort!(append!(ev, out))
end

read_dict(bytes::Vector{UInt8}, dr::UnitRange{Int}) = isempty(dr) ? NODICT : PairDict(dict_pairs(bytes[dr]))

function decode_blocks(bytes::Vector{UInt8}, np::Int, idx::Vector{BlockIndex}, sel::Vector{Int}, dict::PairDict)
    parts = Vector{Vector{NTuple{3,Int64}}}(undef, length(sel))
    Threads.@threads :dynamic for j in eachindex(sel)
        b = idx[sel[j]]
        parts[j] = b.events == 0 ? NTuple{3,Int64}[] : decode_part(bytes[b.offset:b.offset+b.nbytes-1], np, dict, bytes[4])
    end
    return reduce(vcat, parts; init=NTuple{3,Int64}[])
end

"""
    decode_events(bytes) -> Vector{NTuple{3,Int64}}

Decompress the whole file; returns the events sorted.
"""
function decode_events(bytes::Vector{UInt8})
    isfast(bytes) && return Fast.all_events(FastFile(bytes))
    np, blocked, idx, pos, dr = read_header(bytes)
    blocked || return decode_part(bytes[pos:end], np, NODICT, bytes[4])
    return decode_blocks(bytes, np, idx, collect(eachindex(idx)), read_dict(bytes, dr))
end

"""
    EventFile(bytes)

A compressed file opened for repeated look-ups: the block index and the pair dictionary are read once and kept.
Use with `decode_window(file, t_from, t_to)`.
"""
struct EventFile
    bytes::Vector{UInt8}; np::Int; blocked::Bool; idx::Vector{BlockIndex}; pos::Int; dict::PairDict
end
function EventFile(bytes::Vector{UInt8})
    np, blocked, idx, pos, dr = read_header(bytes)
    return EventFile(bytes, np, blocked, idx, pos, read_dict(bytes, dr))
end

"""
    decode_window(file::EventFile, t_from, t_to) -> Vector{NTuple{3,Int64}}
    decode_window(bytes, t_from, t_to)

Events with `t_from <= t <= t_to`, sorted. On a random-access file only the blocks overlapping the window are
decoded; on a single-stream file the whole stream is decoded. For several look-ups in one file, open it once as an `EventFile`.
"""
function decode_window(f::EventFile, t_from::Integer, t_to::Integer)
    ev = f.blocked ? decode_blocks(f.bytes, f.np, f.idx, [k for k in eachindex(f.idx) if f.idx[k].events > 0 &&
                                                         f.idx[k].tmax >= t_from && f.idx[k].tmin <= t_to], f.dict) :
                     decode_part(f.bytes[f.pos:end], f.np, NODICT, f.bytes[4])
    return filter(e -> t_from <= e[1] <= t_to, ev)
end
decode_window(bytes::Vector{UInt8}, t_from::Integer, t_to::Integer) =
    isfast(bytes) ? window_events(FastFile(bytes), t_from, t_to) : decode_window(EventFile(bytes), t_from, t_to)

"""
    file_info(bytes) -> NamedTuple

Settings and block index of a compressed file, without decoding.
"""
function file_info(bytes::Vector{UInt8})
    np, blocked, idx, pos, dr = read_header(bytes)
    dict = isempty(dr) ? nothing : (pairs=get_varint(bytes, first(dr))[1], bytes=length(dr))
    (candidates=np, model=is_sf(bytes) ? :sender : :pair, snapshots=bytes[4] & F_SNAP != 0, swapped=bytes[4] & F_SWAP != 0, random_access=blocked, dictionary=dict, blocks=length(idx), events=blocked ? sum(b.events for b in idx; init=0) : missing,
     bytes=length(bytes), index=[(events=b.events, tmin=b.tmin, tmax=b.tmax, bytes=b.nbytes) for b in idx])
end

# compile the main entry points into the package image
precompile(encode_events, (Vector{NTuple{3,Int64}},))
precompile(decode_events, (Vector{UInt8},))
precompile(decode_window, (Vector{UInt8}, Int, Int))
precompile(decode_window, (EventFile, Int, Int))
precompile(ideal_bits, (Vector{NTuple{3,Int64}},))
