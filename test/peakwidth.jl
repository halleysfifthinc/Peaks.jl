@testset "Peak width" begin
    fs = 100
    T = 1/fs
    t = 0:T:6pi+T
    sint = sin.(t)

    @testset "minima/maxima" begin
        sinpks = argmaxima(sint)
        _, widths, _, _ = peakwidths(sinpks, sint, sint[sinpks]; strict=false, relheight=1)
        @test widths ≈ fill(pi*100, length(sinpks)) atol=.01

        sinpks = argminima(sint)
        _, widths, _, _ = peakwidths(sinpks, sint, abs.(sint[sinpks]); strict=false, relheight=1)
        @test widths ≈ fill(pi*100, length(sinpks)) atol=.01
    end

    _, widths, _, _ = peakwidths([2], [0.,1.,0.], [1.])
    @test widths == [1.]
    _, widths, _, _ = peakwidths([2], [0.,1.,0.], [NaN])
    @test widths[1] === NaN
    _, widths, _, _ = peakwidths([2], [0.,1.,0.], [missing])
    @test widths[1] === missing
    _, widths, _, _ = peakwidths([2], [0.,1.,NaN], [1.]; strict=true)
    @test widths[1] === NaN
    _, widths, _, _ = peakwidths([2], [0.,1.,0.,-1.], [1.]; strict=false)
    _, widthsnan, _, _ = peakwidths([2], [0.,1.,NaN,-1.], [1.]; strict=false)
    @test widths == widthsnan

    @testset "strict" begin
        sinpks = argmaxima(sint)
        _, widths, _, _ = peakwidths(sinpks, sint, ones(length(sinpks)); strict=true, relheight=1)
        @test first(widths) === NaN
        _, widths, _, _ = peakwidths(sinpks, sint, ones(length(sinpks)); strict=false, relheight=1)
        @test first(widths) !== NaN
    end

    @testset "Min/max width" begin
        sinpks = argmaxima(sint)
        _, proms = peakproms(sinpks, sint)

        @test length(first(peakwidths(sinpks, sint, proms; min=pi*75))) == 2
        @test length(first(peakwidths(sinpks, sint, proms; max=pi*75))) == 1

        @test_throws ArgumentError peakwidths(1:3, ones(3), ones(3); max=0.1, min=1)
    end

    @test_throws ArgumentError peakwidths([2], 1:10, [1])
    @test_throws ArgumentError peakwidths!((;proms=[1], widths=[2]))
    @test_throws ArgumentError peakwidths!((;proms=[1], edges=[2]))

    @testset "Filtering empty peaks (issue #84)" begin
        x2 = Float64[0,5,2,2,3,3,1,4,0]

        pks, _ = peakwidths(Int[], x2, Float64[])
        @test isempty(pks)

        pks = argmaxima(x2)
        _, proms = peakproms(pks, x2)
        pks, _ = peakwidths(pks, x2, proms; max=0)
        @test isempty(pks)

        _pks = findmaxima(x2) |> peakproms!() |> peakwidths(; max=0)
        @test isempty(_pks.indices)
    end

    @testset "Peak type (issue #116)" begin
        # the first minima is next to a NaN, so it is also a maxima
        x = [3.0, NaN, 5, 1, 4, 2, 6, 0, 7]
        mins = argminima(x; strict=false)
        _, widths, _, _ = peakwidths(mins, x, [2.0, 4.0, 2.0, 6.0]; strict=false)
        @test widths ≈ [1.0, 7/6, 0.75, 13/14]

        # `peaktype` is checked when there are no peaks
        @test_throws ArgumentError peakwidths(Int[], x, Float64[]; peaktype=:foo)

        # `peaktype` must match `pks.peaktype` (the first maxima is also a minima)
        @test_throws ArgumentError findmaxima(x; strict=false) |> peakproms() |>
            peakwidths(; peaktype=:minima)
        # even if `pks.widths` is already calculated
        @test_throws ArgumentError findmaxima(x) |> peakproms() |> peakwidths() |>
            peakwidths(; peaktype=:minima)

        # `peaktype` is passed through
        @test_throws ArgumentError findmaxima(x)[(:indices, :heights, :data)] |> peakproms() |>
            peakwidths(; peaktype=:minima)

        # `pks.peaktype` stays the last field
        @test keys(peakwidths!(peakproms!(findmaxima(x)))) ==
            (:indices, :heights, :data, :proms, :widths, :edges, :peaktype)

        # `pks.peaktype` is used (the only remaining peak is both a maxima and a minima)
        pks = findminima(x; strict=false) |> peakheights!(; min=2.5) |>
            peakproms!(; strict=false) |> peakwidths!(; strict=false)
        @test pks.widths == [1.0]

        # no `pks.peaktype`
        pks = (; findminima(x; strict=false)[(:indices, :heights, :data)]...,
            proms=[2.0, 4.0, 2.0, 6.0])
        @test peakwidths!(pks; strict=false).widths ≈ [1.0, 7/6, 0.75, 13/14]
    end
end
