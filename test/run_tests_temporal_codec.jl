# Temporal event-stream codec: lossless round trip on synthetic streams (no study data).
using Test
using Random
using Adjacently
using Adjacently.TemporalCodec: encode_events, decode_events, decode_window, EventFile, file_info, ideal_bits,
                                encode_fast, FastFile, person_events, window_events
const TC = Adjacently.TemporalCodec

# A synthetic message stream: repeated pairs, group messages, self-addressed messages, repeated events and new ids.
function synthetic_stream(n::Int; seed::Int=7)
    rng = MersenneTwister(seed)
    ev = NTuple{3,Int64}[]; t = Int64(1_600_000_000); maxid = 5
    while length(ev) < n
        t += rand(rng, (0, 1, 3, 60, 600, 3600))
        u = rand(rng) < 0.05 ? (maxid += 1) : rand(rng, 0:maxid)
        r = rand(rng)
        if r < 0.6                                    # single recipient
            v = rand(rng) < 0.1 ? (maxid += 1) : rand(rng, 0:maxid)
            push!(ev, (t, u, v))
            rand(rng) < 0.05 && push!(ev, (t, u, v))  # repeated event
        elseif r < 0.65
            push!(ev, (t, u, u))                      # self-addressed
        else                                          # group message
            k = rand(rng, 2:6)
            for v in unique(rand(rng, 0:maxid, k))
                push!(ev, (t, u, v))
            end
        end
    end
    ev
end

@testset "TemporalCodec round trip" begin
    for (n, seed) in ((1, 1), (50, 2), (3000, 3))
        ev = synthetic_stream(n; seed=seed)
        b = encode_events(ev; model=:pair)
        @test decode_events(b) == sort(ev)
        bits, _ = ideal_bits(ev)
        @test isfinite(bits) && bits > 0
        @test abs(8 * length(b) - bits) < 0.01 * bits + 128       # range coder close to the ideal length
        @test file_info(b).candidates == 1024 && !file_info(b).random_access
    end
    # a stream with a single event repeated, and with large timestamps and ids
    ev = [(Int64(4_000_000_000), Int64(2^30), Int64(17)) for _ in 1:5]
    @test decode_events(encode_events(ev)) == ev
end

@testset "TemporalCodec options and random access" begin
    ev = sort(synthetic_stream(4000; seed=11))
    b4 = encode_events(ev; candidates=4096)
    @test file_info(b4).candidates == 4096 && decode_events(b4) == ev
    @test_throws ArgumentError encode_events(ev; candidates=8)
    b = encode_events(ev; random_access=true, block_events=700)
    fi = file_info(b)
    @test fi.random_access && fi.blocks >= 5 && fi.events == length(ev)
    @test all(fi.index[k].tmax < fi.index[k+1].tmin for k in 1:fi.blocks-1)   # a timestamp never spans two blocks
    @test decode_events(b) == ev
    for (a, z) in ((ev[1][1], ev[1][1]), (ev[900][1], ev[2500][1]), (ev[end][1] + 1, ev[end][1] + 10), (0, typemax(Int64)))
        @test decode_window(b, a, z) == filter(e -> a <= e[1] <= z, ev)
    end
    bs = encode_events(ev)
    @test decode_window(bs, ev[100][1], ev[200][1]) == filter(e -> ev[100][1] <= e[1] <= ev[200][1], ev)
    @test_throws ArgumentError decode_events(UInt8[0x00, 0x01, 0x02, 0x03, 0x04])
end

# A stream over `npairs` fixed contacts with ids spread out, so pairs recur across blocks.
function contact_stream(n::Int, npairs::Int; seed::Int=5)
    rng = MersenneTwister(seed); ids = sort!(unique!(rand(rng, 0:10^6, 2000)))
    contacts = [(rand(rng, ids), rand(rng, ids)) for _ in 1:npairs]
    [(Int64(1000 + 7i), Int64.(rand(rng, contacts))...) for i in 1:n]
end

@testset "TemporalCodec pair dictionary" begin
    ev = contact_stream(6000, 1500)
    enc(d; e=ev, B=1000) = encode_events(e; random_access=true, block_events=B, dictionary=d, model=:pair)
    on = enc(:on); off = enc(:off); auto = enc(:auto)
    @test file_info(on).dictionary.pairs > 1000 && file_info(off).dictionary === nothing
    @test decode_events(on) == ev && decode_events(off) == ev
    a, z = ev[2500][1], ev[3100][1]
    @test decode_window(on, a, z) == filter(e -> a <= e[1] <= z, ev)
    @test isempty(decode_window(on, ev[end][1] + 1, ev[end][1] + 2))
    f = EventFile(on)          # opened once, many look-ups, same answers as opening it each time
    @test all(1:8) do i
        x, y = ev[(i * length(ev)) ÷ 9][1], ev[min(end, (i * length(ev)) ÷ 9 + 40i)][1]
        decode_window(f, x, y) == filter(e -> x <= e[1] <= y, ev) == decode_window(on, x, y)
    end
    @test length(on) < length(off) && auto == on               # recurring contacts: the dictionary pays
    ring = [(Int64(1000 + 7i), Int64(i % 300), Int64((i + 1) % 300)) for i in 1:6000]   # already predictable in a block
    @test length(enc(:on; e=ring)) > length(enc(:off; e=ring)) && enc(:auto; e=ring) == enc(:off; e=ring)
    mixed = sort(synthetic_stream(3000; seed=4))               # group, self-addressed and repeated events
    @test decode_events(enc(:on; e=mixed, B=500)) == mixed
    @test enc(:on; B=10^6) == enc(:off; B=10^6)                # one block: nothing recurs
    ps = TC.recurring_pairs([TC.first_uses(b) for b in TC.cut_blocks(ev, 1000)])
    @test TC.dict_pairs(TC.dict_bytes(ps)) == ps
    @test_throws ArgumentError encode_events(ev; dictionary=:on)
    @test_throws ArgumentError enc(:maybe)
    @test_throws ArgumentError decode_events(on[1:end-1])
end

# Daily records: many senders per timestamp; and a course log: people walk through the same items in order.
function daily_stream(days::Int; seed::Int=6)
    rng = MersenneTwister(seed); ev = NTuple{3,Int64}[]
    for d in 1:days, u in 1:300
        rand(rng) < 0.4 && append!(ev, [(Int64(86400d), Int64(u), Int64(1000 + v)) for v in unique(rand(rng, 1:80, rand(rng, 1:3)))])
    end
    sort!(ev)
end
function course_stream(n::Int; seed::Int=8)
    rng = MersenneTwister(seed); at = zeros(Int, 200); ev = NTuple{3,Int64}[]; t = Int64(0)
    while length(ev) < n
        u = rand(rng, 1:200); t += rand(rng, 1:30)
        at[u] = rand(rng) < 0.9 ? mod1(at[u] + 1, 60) : rand(rng, 1:60)
        push!(ev, (t, Int64(u), Int64(500 + at[u])))
    end
    ev
end

@testset "TemporalCodec sender-first coder" begin
    for ev in (daily_stream(40), course_stream(4000), sort(synthetic_stream(3000; seed=9)))
        s = encode_events(ev; model=:sender); p = encode_events(ev; model=:pair)
        @test file_info(s).model == :sender && file_info(p).model == :pair
        @test decode_events(s) == ev && decode_events(p) == ev
        @test encode_events(ev) == (length(s) < length(p) ? s : p)
    end
    @test file_info(encode_events(daily_stream(40))).model == :sender
    @test file_info(encode_events(course_stream(4000))).model == :sender
    ev = course_stream(5000)
    b = encode_events(ev; random_access=true, block_events=1000)
    @test file_info(b).model == :sender && file_info(b).blocks == 5 && decode_events(b) == ev
    a, z = ev[1500][1], ev[2600][1]
    @test decode_window(b, a, z) == filter(e -> a <= e[1] <= z, ev)
    for e in (NTuple{3,Int64}[], [(Int64(5), Int64(2)^31 - 1, Int64(0))], [(Int64(9), Int64(3), Int64(3)) for _ in 1:4])
        @test decode_events(encode_events(e; model=:sender)) == e
    end
    @test_throws ArgumentError encode_events(ev; model=:other)
    @test_throws ArgumentError encode_events(ev; model=:sender, random_access=true, dictionary=:on)
end

@testset "TemporalCodec snapshots" begin
    TC = Adjacently.TemporalCodec
    rng = Random.MersenneTwister(5)
    # a clustered network recorded at one timestamp, then single events
    net = unique([(Int64(500), Int64(20 * c + a), Int64(20 * c + b)) for c in 0:149 for a in 0:19 for b in 0:19 if a != b && rand(rng) < 0.6])
    later = [(Int64(500 + 7k), Int64(rand(rng, 0:3500)), Int64(rand(rng, 0:3500))) for k in 1:3000]
    early = [(Int64(k ÷ 3), Int64(rand(rng, 0:200)), Int64(rand(rng, 0:200))) for k in 1:900]
    ev = vcat(early, net, net[1:50], later); s = sort(ev)     # 50 repeated events inside the snapshot
    @test length(net) >= TC.SNAP_MIN
    g = TC.frames_of(filter(e -> e[1] == 500, ev))[1][2]; h = TC.snapshot_groups(TC.snapshot_bytes(g))
    @test [(x.u, x.recs, x.cnts) for x in h] == [(x.u, x.recs, x.cnts) for x in g]
    for m in (:pair, :sender, :auto)
        b = encode_events(ev; model=m)
        @test file_info(b).snapshots && decode_events(b) == s
    end
    b = encode_events(ev; snapshots=:off)
    @test !file_info(b).snapshots && decode_events(b) == s && length(encode_events(ev)) < length(b)
    for d in (:off, :on)
        r = encode_events(ev; random_access=true, block_events=1000, dictionary=d, model=:pair)
        @test decode_events(r) == s && file_info(r).events == length(s)
        @test decode_window(r, 500, 500) == filter(e -> e[1] == 500, s)
        @test decode_window(r, 501, 9000) == filter(e -> 501 <= e[1] <= 9000, s)
    end
    r = encode_events(ev; random_access=true, block_events=1000, model=:sender); @test decode_events(r) == s
    @test decode_events(encode_events(net)) == sort(net)       # nothing but a snapshot
    @test !file_info(encode_events(later)).snapshots
    old = encode_events(later); old[3] = 0x01; @test_throws ArgumentError decode_events(old)
    @test_throws ArgumentError encode_events(ev; snapshots=:on)
end

@testset "TemporalCodec static graphs by common neighbours" begin
    TC = Adjacently.TemporalCodec; rng = Random.MersenneTwister(8)
    # overlapping groups: every member of a group is linked to every other
    E = Set{Tuple{Int64,Int64}}()
    for _ in 1:260
        g = unique(rand(rng, 0:700, 14) .+ rand(rng, 0:60) * 10)
        for a in g, b in g; a < b && push!(E, (a, b)); end
    end
    und = sort!([(Int64(9), a, b) for (a, b) in E]); mixed = sort!(vcat([rand(rng) < 0.5 ? (t, a, b) : (t, b, a) for (t, a, b) in und], [(Int64(9), b, a) for (t, a, b) in und[1:200]], [(Int64(9), Int64(5), Int64(5))], und[1:9]))
    @test length(und) >= TC.SNAP_MIN ÷ 2
    for ev in (und, mixed)
        g = TC.frames_of(ev)[1][2]; b = TC.snapshot_bytes(g); h = TC.snapshot_groups(b)
        @test [(x.u, x.recs, x.cnts) for x in h] == [(x.u, x.recs, x.cnts) for x in g]
        _, pos = TC.get_varint(b, 1); _, pos = TC.get_varint(b, pos); @test b[pos] & 0x04 != 0
    end
    for f in ("one population", "two populations"), groups in (false, true)       # sender-first coder: header choices
        ev = NTuple{3,Int64}[]
        for t in 1:700
            u = rand(rng, 0:60); off = f == "one population" ? 0 : 100
            for v in unique(rand(rng, 0:50, groups ? 5 : 1)); push!(ev, (t, u, v + off)); end
        end
        @test decode_events(encode_events(ev; model=:sender)) == sort(ev)
    end
end

@testset "TemporalCodec swapped sides and tiny files" begin
    # people go through a list of items in order; the item stands in the first column, so the second one is easier to code first
    R = Xoshiro(5); ev = NTuple{3,Int64}[]; t = 0; at = rand(R, 0:300, 60)
    for _ in 1:4000
        k = rand(R, 1:60); at[k] = mod(at[k] + 1, 301); t += rand(R, 1:40); push!(ev, (t, at[k], 1000 + k))
    end
    b = encode_events(ev); @test file_info(b).swapped; @test decode_events(b) == sort(ev)
    r = encode_events(ev; model=:sender, random_access=true, block_events=1000)
    @test decode_events(r) == sort(ev); @test decode_window(r, 500, 9000) == filter(e -> 500 <= e[1] <= 9000, sort(ev))
    @test !file_info(encode_events(ev; model=:pair)).swapped
    for n in 0:3, ra in (false, true)
        e = NTuple{3,Int64}[(k, 5, k) for k in 1:n]; @test decode_events(encode_events(e; random_access=ra)) == e
    end
end

@testset "TemporalCodec repeated events" begin
    # every sender has a usual number of repeats: knowing the sender must make the counts cheap
    R = Xoshiro(5); usual = rand(R, 1:9, 40); ev = NTuple{3,Int64}[]; free = NTuple{3,Int64}[]; t = 0
    for _ in 1:3000
        t += rand(R, 1:50); u = rand(R, 1:40); v = rand(R, 1:500)
        for _ in 1:usual[u]; push!(ev, (t, u, v)); end
        for _ in 1:rand(R, 1:9); push!(free, (t, u, v)); end
    end
    x = TC.encode_events(ev; model=:sender); y = TC.encode_events(free; model=:sender)
    @test TC.decode_events(x) == sort(ev)
    @test TC.decode_events(y) == sort(free)
    @test length(x) + 700 < length(y)
    big = [(Int64(i ÷ 3000), Int64(i ÷ 3000 % 2), Int64(7)) for i in 0:20000]      # very large counts
    @test TC.decode_events(TC.encode_events(big; model=:sender)) == big
end

@testset "TemporalCodec fast search files" begin
    R = Xoshiro(9); E3 = NTuple{3,Int64}; big = Int64(1) << 59
    streams = [E3[], E3[(5, 3, 3)], fill((7, 2, 9), 100), synthetic_stream(3000), E3[(rand(R, 0:50), rand(R, 0:5), rand(R, 0:5)) for _ in 1:2000],
               E3[(rand(R, 0:big), rand(R, 0:4big), rand(R, 0:4big)) for _ in 1:300], E3[(i ÷ 50, 1, i % 50) for i in 1:3000], E3[(i, i, 0) for i in 1:3000]]
    for ev in streams, by in (:sender, :recipient, :time, :both), B in (1, 32)
        s = sort(ev); b = encode_fast(ev; by=by, block_events=B); f = FastFile(b); col = by == :recipient ? 3 : 2
        @test decode_events(b) == s
        people = isempty(s) ? [0] : [rand(R, s)[col] for _ in 1:10]
        @test all(p -> person_events(f, p) == filter(e -> e[col] == p, s), [people; 123456789])
        times = isempty(s) ? [0] : [rand(R, s)[1] for _ in 1:10]
        @test all(t -> decode_window(b, t - 3, t + 3) == filter(e -> t - 3 <= e[1] <= t + 3, s), times)
    end
    @test_throws ArgumentError encode_fast(E3[(1, -1, 2)]); @test_throws ArgumentError encode_fast(E3[(1, 1, 2)]; by=:other)
end

# The bytes of a file must not depend on the processor: a fixed list, made without library random numbers, has known fingerprints (FNV-1a).
@testset "TemporalCodec same bytes on every processor" begin
    function fixed_list(n)
        x = UInt64(88172645463325252); r(k) = (x ⊻= x << 13; x ⊻= x >> 7; x ⊻= x << 17; Int64(x % UInt64(k)))
        ev = NTuple{3,Int64}[]; t = Int64(1_000_000_000)
        while length(ev) < n
            t += r(4) == 0 ? r(5000) : r(60); u = min(r(300), r(300))
            if r(3) == 0 && length(ev) > 5
                e = ev[end-r(5)]; push!(ev, (t, e[3], e[2]))
            else
                for _ in 1:1+r(3); push!(ev, (t, u, (u * 7 + min(r(40), r(40))) % 300)); end
            end
        end
        sort!(ev[1:n])
    end
    fnv(b) = foldl((h, x) -> (h ⊻ x) * 0x00000100000001b3, b; init=0xcbf29ce484222325)
    ev = fixed_list(3000)
    for (m, len, h) in ((:sender, 6128, 0x1180afffe0057d52), (:pair, 6562, 0x04912b3b683a2772))
        b = encode_events(ev; model=m); @test length(b) == len; @test fnv(b) == h; @test decode_events(b) == ev
    end
end

# Every sum of fractions that decides how a file is read has its order of additions written out. These fingerprints show a change of that order at once;
# a whole file can hide it, because most last-digit differences do not change a coded bit.
@testset "TemporalCodec sums in a fixed order" begin
    function prints()
        h = UInt64(88172645463325252); f = UInt64(0xcbf29ce484222325)
        nx() = (h ⊻= h << 13; h ⊻= h >> 7; h ⊻= h << 17; (h % Int64) / 2.0^63)
        for _ in 1:200, n in (19, 29, 84, 91)
            w = [nx() for _ in 1:n, _ in 1:2]; x = [8 * nx() for _ in 1:n]
            for y in (TC.fixed_dot(w, x, 2, n), TC.fixed_sum(w, n, n)); f = (f ⊻ reinterpret(UInt64, y)) * 0x100000001b3; end
        end
        f
    end
    @test prints() == 0x480446f4721099a1
end
