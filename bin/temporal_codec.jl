#!/usr/bin/env julia
# Command-line front end of Adjacently.TemporalCodec (lossless compression of timestamped event streams).
#
#   julia --project -t auto bin/temporal_codec.jl encode events.csv out.tc [--candidates N] [--model auto|pair|sender]
#                                                       [--random-access [--block-events N] [--dictionary auto|on|off]]
#   julia --project bin/temporal_codec.jl encode events.csv out.tf --fast sender|recipient|time|both [--block-events N]
#   julia --project -t auto bin/temporal_codec.jl decode in.tc events.csv [--from T] [--to T] [--person P]
#   julia --project bin/temporal_codec.jl info in.tc
#
# events.csv: one event per line, "t,u,v" (timestamp, sender, recipient), non-negative integers.
# --candidates N     pair candidates ranked by the pair models (default 1024; 4096 is slower, slightly smaller)
# --model M          pair = predict who talks to whom as a pair (messages, replies); sender = senders in id order, then
#                    their recipients (daily records, course or purchase logs); auto (default) = run both and keep the
#                    smaller file, stopping one early when it is clearly behind (with --random-access: judged on samples)
# A timestamp holding a whole network (20,000 events or more) is stored as a static graph when a trial shows it pays.
# --random-access    independent time blocks with an index; decoding a time window reads only its blocks
# --block-events N   events per block with --random-access (default 10000); smaller blocks: faster look-ups, larger file
# --dictionary M     with --random-access: store the pairs that recur across blocks once (default auto)
#                    auto = code a few short samples both ways and keep the dictionary only if it should pay
# --fast BY          a larger file that is searched in microseconds: BY = sender or recipient (all events of one person),
#                    time (all events of a moment), both (time, plus an index of senders). Default 32 events per block
# --person P         with decode, for files written with --fast: only the events of sender P (recipient P after --fast recipient)
# --from/--to T      decode only the events with from <= t <= to

using Adjacently.TemporalCodec

function usage()
    println(stderr, """usage:
      temporal_codec.jl encode events.csv out.tc [--candidates N] [--model auto|pair|sender]
                               [--random-access [--block-events N] [--dictionary auto|on|off]]
      temporal_codec.jl encode events.csv out.tf --fast sender|recipient|time|both [--block-events N]
      temporal_codec.jl decode in.tc events.csv [--from T] [--to T] [--person P]
      temporal_codec.jl info in.tc""")
    exit(2)
end

function parse_opts(args)
    pos = String[]; opt = Dict{String,String}(); i = 1
    while i <= length(args)
        a = args[i]
        if a == "--random-access"
            opt[a] = "1"
        elseif a in ("--candidates", "--model", "--block-events", "--dictionary", "--from", "--to", "--fast", "--person")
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
        if haskey(opt, "--fast")
            by = opt["--fast"]; by in ("sender", "recipient", "time", "both") && all(k -> k in ("--fast", "--block-events"), keys(opt)) || usage()
            ev = load_events(pos[1]); t = time(); b = encode_fast(ev; by=Symbol(by), block_events=parse(Int, get(opt, "--block-events", "32"))); write(pos[2], b)
            println("events ", length(ev), " bytes ", length(b), " bits/event ", round(8 * length(b) / max(1, length(ev)), digits=4), " fast by ", by, " time ", round(time() - t, digits=1), " s"); return
        end
        ra = haskey(opt, "--random-access"); dict = get(opt, "--dictionary", "auto")
        if !ra && (haskey(opt, "--block-events") || haskey(opt, "--dictionary"))
            println(stderr, "--block-events and --dictionary need --random-access"); usage()
        end
        dict in ("auto", "on", "off") || usage()
        model = get(opt, "--model", "auto"); model in ("auto", "pair", "sender") || usage()
        ev = load_events(pos[1])
        t = time()
        b = encode_events(ev; candidates=parse(Int, get(opt, "--candidates", "1024")),
                          random_access=ra, dictionary=Symbol(dict), model=Symbol(model),
                          block_events=parse(Int, get(opt, "--block-events", "10000")))
        write(pos[2], b)
        fi = file_info(b); d = fi.dictionary; md = string(fi.model, fi.snapshots ? " + snapshots" : "", fi.swapped ? " swapped" : "")
        println("events ", length(ev), " bytes ", length(b), " bits/event ", round(8 * length(b) / max(1, length(ev)), digits=4), " model ", md,
                ra ? (d === nothing ? " dictionary none" : " dictionary $(d.pairs) pairs $(d.bytes) bytes") : "", " time ", round(time() - t, digits=1), " s")
    elseif cmd == "decode" && length(pos) == 2
        b = read(pos[1]); t = time(); haskey(opt, "--person") && !isfast(b) && (println(stderr, "--person needs a file written with --fast"); exit(2))
        if haskey(opt, "--person")
            a = parse(Int64, get(opt, "--from", "0")); z = parse(Int64, get(opt, "--to", string(typemax(Int64))))
            ev = filter(e -> a <= e[1] <= z, person_events(FastFile(b), parse(Int64, opt["--person"]))); save_events(pos[2], ev); println("events ", length(ev), " time ", round(time() - t, digits=1), " s"); return
        end
        ev = haskey(opt, "--from") || haskey(opt, "--to") ?
             decode_window(b, parse(Int64, get(opt, "--from", "0")), parse(Int64, get(opt, "--to", string(typemax(Int64))))) :
             decode_events(b)
        save_events(pos[2], ev)
        println("events ", length(ev), " time ", round(time() - t, digits=1), " s")
    elseif cmd == "info" && length(pos) == 1
        b = read(pos[1]); isfast(b) && (println(FastFile(b)); return); fi = file_info(b)
        println("bytes ", fi.bytes, " candidates ", fi.candidates, " model ", fi.model, fi.snapshots ? " + snapshots" : "", " random_access ", fi.random_access,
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
