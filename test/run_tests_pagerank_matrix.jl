# Unit tests for get_sparse_P_matrix + PR(P) on small synthetic graphs.
using Test
using LightGraphs: add_edge!, nv, outneighbors
using Adjacently.CustomLightGraphs: SimpleDiGraph
using SparseArrays: SparseMatrixCSC
using Adjacently.Graph: get_sparse_P_matrix
using Adjacently.PageRank: PR

function undirected_digraph(n, edges)
    g = SimpleDiGraph{UInt32}(n)
    for (u, v) in edges
        add_edge!(g, UInt32(u), UInt32(v)); add_edge!(g, UInt32(v), UInt32(u))
    end
    return g
end

# Reference PageRank by dense power iteration, written independently of the library.
function reference_pr(g; damping=0.85, iters=500)
    n = nv(g)
    pr = fill(1/n, n)
    for _ in 1:iters
        nxt = fill((1 - damping)/n, n)
        for u in 1:n
            outs = outneighbors(g, u)
            for v in outs
                nxt[v] += damping * pr[u] / length(outs)
            end
        end
        pr = nxt
    end
    return pr
end

@testset "get_sparse_P_matrix + PR" begin
    star = undirected_digraph(5, [(1, j) for j in 2:5])
    path = undirected_digraph(3, [(1, 2), (2, 3)])
    directed = SimpleDiGraph{UInt32}(4)
    for (u, v) in [(1, 2), (1, 3), (2, 3), (3, 1), (4, 3)]
        add_edge!(directed, UInt32(u), UInt32(v))
    end

    @testset "default is row-stochastic" begin
        P = get_sparse_P_matrix(directed)
        @test P[1, 2] ≈ 0.5 && P[1, 3] ≈ 0.5
        @test all(≈(1.0), sum(Matrix(P), dims=2))
        Pc = get_sparse_P_matrix(directed; column_stochastic=true)
        @test Matrix(Pc) ≈ Matrix(P)'
    end

    for (name, g) in [("star", star), ("path", path), ("directed", directed)]
        @testset "PR matches reference on $name" begin
            pr = PR(get_sparse_P_matrix(g); damping=0.85, epsilon=1e-12, max_iter=10_000)
            @test pr ≈ reference_pr(g) atol=1e-8
            @test sum(pr) ≈ 1.0 atol=1e-8
        end
    end

    @testset "hub ranks first" begin
        pr = PR(get_sparse_P_matrix(star); damping=0.85, epsilon=1e-12, max_iter=10_000)
        @test argmax(pr) == 1
        @test pr[1] ≈ 0.4757 atol=1e-4
        @test all(pr[2:5] .≈ pr[2])
        pp = PR(get_sparse_P_matrix(path); damping=0.85, epsilon=1e-12, max_iter=10_000)
        @test pp[2] ≈ 0.4865 atol=1e-4
    end
end
