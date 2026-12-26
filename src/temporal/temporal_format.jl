# File container: a small header naming the settings, then either one adaptive stream or independent time blocks
# with an index (random access by time window).
#
#   bytes 1-2  "TC"            magic
#   byte  3    format version  (1; 2 when a pair dictionary is present)
#   byte  4    flags           bit 0: blocks (random access), bit 1: pair dictionary
#   varint     candidates      pair candidates kept by the pair models
#   dictionary:     varint bytes, then the dictionary (temporal_dict.jl)
#   single stream:  the range-coded stream
#   blocks:         varint block count, then per block: varint events, varint first timestamp,
#                   varint (last - first timestamp), varint stream bytes; then the block streams in order

const DEFAULT_CANDIDATES = 1024
const MIN_CANDIDATES = 16
const MAX_CANDIDATES = 1 << 16
const DEFAULT_BLOCK_EVENTS = 100_000
const FORMAT_VERSION = 0x01
const FORMAT_VERSION_DICT = 0x02
const F_BLOCKS = 0x01
const F_DICT = 0x02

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
    encode_events(events; candidates=1024, random_access=false, block_events=100_000, dictionary=:auto) -> Vector{UInt8}

Compress a list of `(t, u, v)` events (non-negative integers, ids below 2^31).

- `candidates`: number of recent pairs the pair models rank (more is slower and usually slightly smaller).
- `random_access=true`: cut the events into independent time blocks of about `block_events` events, coded in
  parallel threads, with an index; `decode_window` then decodes only the blocks a time window needs.
- `dictionary` (random access only): store the pairs that recur across blocks once, for use by all blocks.
  `:on`, `:off`, or `:auto`, which codes a few short samples both ways and keeps the dictionary only when the
  expected saving exceeds its size.
"""
function encode_events(events::Vector{NTuple{3,Int64}}; candidates::Integer=DEFAULT_CANDIDATES,
                       random_access::Bool=false, block_events::Integer=DEFAULT_BLOCK_EVENTS, dictionary::Symbol=:auto)
    check_events(events); np = check_candidates(candidates)
    block_events >= 1 || throw(ArgumentError("block_events must be >= 1"))
    dictionary in (:auto, :on, :off) || throw(ArgumentError("dictionary must be :auto, :on or :off"))
    if !random_access
        dictionary == :on && throw(ArgumentError("the pair dictionary needs random_access=true"))
        out = UInt8[0x54, 0x43, FORMAT_VERSION, 0x00]
        put_varint!(out, np)
        return append!(out, encode_stream(events, np))
    end
    blocks = cut_blocks(sort(events), Int(block_events))
    dict, db = dictionary == :off ? (NODICT, UInt8[]) : choose_dict(blocks, np, dictionary == :auto)
    streams = Vector{Vector{UInt8}}(undef, length(blocks))
    Threads.@threads :dynamic for k in eachindex(blocks)
        streams[k] = encode_stream(blocks[k], np, dict)
    end
    out = isempty(db) ? UInt8[0x54, 0x43, FORMAT_VERSION, F_BLOCKS] : UInt8[0x54, 0x43, FORMAT_VERSION_DICT, F_BLOCKS | F_DICT]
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
    ((bytes[3] == FORMAT_VERSION && flags in (0x00, F_BLOCKS)) || (bytes[3] == FORMAT_VERSION_DICT && flags == F_BLOCKS | F_DICT)) ||
        throw(ArgumentError("unsupported format version $(bytes[3]) (flags $flags)"))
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

function decode_blocks(bytes::Vector{UInt8}, np::Int, idx::Vector{BlockIndex}, sel::Vector{Int}, dr::UnitRange{Int})
    dict = isempty(dr) || isempty(sel) ? NODICT : PairDict(dict_pairs(bytes[dr]))
    parts = Vector{Vector{NTuple{3,Int64}}}(undef, length(sel))
    Threads.@threads :dynamic for j in eachindex(sel)
        b = idx[sel[j]]
        parts[j] = b.events == 0 ? NTuple{3,Int64}[] : decode_stream(bytes[b.offset:b.offset+b.nbytes-1], np, dict)
    end
    return reduce(vcat, parts; init=NTuple{3,Int64}[])
end

"""
    decode_events(bytes) -> Vector{NTuple{3,Int64}}

Decompress the whole file; returns the events sorted.
"""
function decode_events(bytes::Vector{UInt8})
    np, blocked, idx, pos, dr = read_header(bytes)
    blocked || return decode_stream(bytes[pos:end], np)
    return decode_blocks(bytes, np, idx, collect(eachindex(idx)), dr)
end

"""
    decode_window(bytes, t_from, t_to) -> Vector{NTuple{3,Int64}}

Events with `t_from <= t <= t_to`, sorted. On a random-access file only the blocks overlapping the window are
decoded; on a single-stream file the whole stream is decoded.
"""
function decode_window(bytes::Vector{UInt8}, t_from::Integer, t_to::Integer)
    np, blocked, idx, pos, dr = read_header(bytes)
    ev = blocked ? decode_blocks(bytes, np, idx, [k for k in eachindex(idx) if idx[k].events > 0 &&
                                                 idx[k].tmax >= t_from && idx[k].tmin <= t_to], dr) :
                   decode_stream(bytes[pos:end], np)
    return filter(e -> t_from <= e[1] <= t_to, ev)
end

"""
    file_info(bytes) -> NamedTuple

Settings and block index of a compressed file, without decoding.
"""
function file_info(bytes::Vector{UInt8})
    np, blocked, idx, pos, dr = read_header(bytes)
    dict = isempty(dr) ? nothing : (pairs=get_varint(bytes, first(dr))[1], bytes=length(dr))
    (candidates=np, random_access=blocked, dictionary=dict, blocks=length(idx), events=blocked ? sum(b.events for b in idx; init=0) : missing,
     bytes=length(bytes), index=[(events=b.events, tmin=b.tmin, tmax=b.tmax, bytes=b.nbytes) for b in idx])
end

# compile the main entry points into the package image
precompile(encode_events, (Vector{NTuple{3,Int64}},))
precompile(decode_events, (Vector{UInt8},))
precompile(decode_window, (Vector{UInt8}, Int, Int))
precompile(ideal_bits, (Vector{NTuple{3,Int64}},))
