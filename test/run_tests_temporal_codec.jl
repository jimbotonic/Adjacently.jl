# Temporal event-stream codec: lossless round trip on synthetic streams (no study data).
using Test
using Random
using Adjacently
using Adjacently.TemporalCodec: encode_events, decode_events, decode_window, file_info, ideal_bits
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
        b = encode_events(ev)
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
    enc(d; e=ev, B=1000) = encode_events(e; random_access=true, block_events=B, dictionary=d)
    on = enc(:on); off = enc(:off); auto = enc(:auto)
    @test file_info(on).dictionary.pairs > 1000 && file_info(off).dictionary === nothing
    @test decode_events(on) == ev && decode_events(off) == ev
    a, z = ev[2500][1], ev[3100][1]
    @test decode_window(on, a, z) == filter(e -> a <= e[1] <= z, ev)
    @test isempty(decode_window(on, ev[end][1] + 1, ev[end][1] + 2))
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
