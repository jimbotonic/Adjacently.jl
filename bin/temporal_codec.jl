#!/usr/bin/env julia
# Command-line front end of Adjacently.TemporalCodec (lossless compression of timestamped event streams).
#
#   julia --project -t auto bin/temporal_codec.jl encode events.csv out.tc [--candidates N]
#                                                       [--random-access [--block-events N] [--dictionary auto|on|off]]
#   julia --project -t auto bin/temporal_codec.jl decode in.tc events.csv [--from T] [--to T]
#   julia --project bin/temporal_codec.jl info in.tc
#
# events.csv: one event per line, "t,u,v" (timestamp, sender, recipient), non-negative integers.
# --candidates N     pair candidates ranked by the pair models (default 1024; 4096 is slower, slightly smaller)
# --random-access    independent time blocks with an index; decoding a time window reads only its blocks
# --block-events N   events per block with --random-access (default 100000); smaller blocks: faster look-ups, larger file
# --dictionary M     with --random-access: store the pairs that recur across blocks once (default auto)
#                    auto = code a few short samples both ways and keep the dictionary only if it should pay
# --from/--to T      decode only the events with from <= t <= to

using Adjacently.TemporalCodec

function usage()
    println(stderr, """usage:
      temporal_codec.jl encode events.csv out.tc [--candidates N]
                               [--random-access [--block-events N] [--dictionary auto|on|off]]
      temporal_codec.jl decode in.tc events.csv [--from T] [--to T]
      temporal_codec.jl info in.tc""")
    exit(2)
end

function parse_opts(args)
    pos = String[]; opt = Dict{String,String}(); i = 1
    while i <= length(args)
        a = args[i]
        if a == "--random-access"
            opt[a] = "1"
        elseif a in ("--candidates", "--block-events", "--dictionary", "--from", "--to")
            i < length(args) || usage()
            opt[a] = args[i+1]; i += 1
        elseif startswith(a, "--")
            println(stderr, "unknown option $a"); usage()
        else
            push!(pos, a)
        end
        i += 1
    end
    pos, opt
end

function main(args)
    isempty(args) && usage()
    cmd = args[1]; pos, opt = parse_opts(args[2:end])
    if cmd == "encode" && length(pos) == 2
        ra = haskey(opt, "--random-access"); dict = get(opt, "--dictionary", "auto")
        if !ra && (haskey(opt, "--block-events") || haskey(opt, "--dictionary"))
            println(stderr, "--block-events and --dictionary need --random-access"); usage()
        end
        dict in ("auto", "on", "off") || usage()
        ev = load_events(pos[1])
        t = time()
        b = encode_events(ev; candidates=parse(Int, get(opt, "--candidates", "1024")),
                          random_access=ra, dictionary=Symbol(dict),
                          block_events=parse(Int, get(opt, "--block-events", "100000")))
        write(pos[2], b)
        d = file_info(b).dictionary
        println("events ", length(ev), " bytes ", length(b), " bits/event ", round(8 * length(b) / max(1, length(ev)), digits=4),
                ra ? (d === nothing ? " dictionary none" : " dictionary $(d.pairs) pairs $(d.bytes) bytes") : "", " time ", round(time() - t, digits=1), " s")
    elseif cmd == "decode" && length(pos) == 2
        b = read(pos[1]); t = time()
        ev = haskey(opt, "--from") || haskey(opt, "--to") ?
             decode_window(b, parse(Int64, get(opt, "--from", "0")), parse(Int64, get(opt, "--to", string(typemax(Int64))))) :
             decode_events(b)
        save_events(pos[2], ev)
        println("events ", length(ev), " time ", round(time() - t, digits=1), " s")
    elseif cmd == "info" && length(pos) == 1
        fi = file_info(read(pos[1]))
        println("bytes ", fi.bytes, " candidates ", fi.candidates, " random_access ", fi.random_access,
                fi.random_access ? " blocks $(fi.blocks) events $(fi.events)" : "",
                fi.dictionary === nothing ? "" : " dictionary $(fi.dictionary.pairs) pairs $(fi.dictionary.bytes) bytes")
        for (k, b) in enumerate(fi.index)
            println("  block ", k, " events ", b.events, " t ", b.tmin, "..", b.tmax, " bytes ", b.bytes)
        end
    else
        usage()
    end
end

main(ARGS)
