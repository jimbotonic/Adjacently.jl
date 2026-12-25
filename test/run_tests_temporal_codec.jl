# Temporal event-stream codec: lossless round trip on synthetic streams (no study data).
using Test
using Random
using Adjacently
using Adjacently.TemporalCodec: encode_events, decode_events, ideal_bits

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
    end
    # a stream with a single event repeated, and with large timestamps and ids
    ev = [(Int64(4_000_000_000), Int64(2^30), Int64(17)) for _ in 1:5]
    @test decode_events(encode_events(ev)) == ev
end
