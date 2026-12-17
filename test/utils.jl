using Peaks: check_known_fields_equal_length, check_has_required_fields, resolve_peaktype,
    pks_peaktype, addfields
@testset "Utility functions" begin
    @test_throws DimensionMismatch check_known_fields_equal_length((;indices=rand(4), heights=rand(3)))
    @test_throws ArgumentError check_has_required_fields((;nonstandard=1))

    @test_throws DimensionMismatch filterpeaks!((;indices=rand(4), heights=rand(4)), rand(Bool, 5))
    @test_throws ArgumentError filterpeaks!((;indices=rand(4), heights=rand(4)), :proms; max=1)

    let
        x = [0,5,2,3,3,1,4,0]
        pks = findmaxima(x)
        inds, heights = peakheights(pks.indices, pks.heights; max=4)
        pksh = peakheights(pks; max=4)
        pkshfilt = filterpeaks!(peakheights(pks), :heights; max=4)
        pkshfilt2 = filterpeaks!(peakheights(pks), Bool[0, 1, 1])
        pkshfilt3 = filterpeaks!(peakheights(pks)) do pk
            pk.heights ≤ 4
        end

        @test heights == pksh.heights
        @test heights == pkshfilt.heights
        @test heights == pkshfilt2.heights
        @test heights == pkshfilt3.heights
    end

    @testset "resolve_peaktype" begin
        x = [0,5,2,3,3,1,4,0]
        maxs = argmaxima(x) # [2, 4, 7]; 4 is a plateau
        mins = argminima(x) # [3, 6]

        @test resolve_peaktype(nothing, maxs, x) === :maxima
        @test resolve_peaktype(nothing, mins, x) === :minima

        # invalid `peaktype`
        @test_throws ArgumentError resolve_peaktype(:foo, maxs, x)
        @test_throws ArgumentError resolve_peaktype("maxima", maxs, x)

        # no peaks
        @test resolve_peaktype(nothing, Int[], x) === :maxima
        @test resolve_peaktype(:minima, Int[], x) === :minima

        @testset "guessed (peaktype=nothing)" begin
            # not a peak
            @test_throws ArgumentError resolve_peaktype(nothing, [2], [0, 1, 2])

            # peak type determined by non-first peak (ambiguous earlier peak(s))
            for gap in (NaN, missing)
                @test resolve_peaktype(nothing, [2, 5], [gap, 1, gap, 2, 3, 2]) === :maxima
                @test resolve_peaktype(nothing, [2, 5], [gap, 1, gap, 3, 2, 3]) === :minima
            end

            # every peak is both, but (non NaN/missing) `x` is constant
            @test resolve_peaktype(nothing, [1], zeros(10)) === :maxima
            for gap in (NaN, missing)
                @test resolve_peaktype(nothing, [2], [gap, 1, gap]) === :maxima
            end
            @test resolve_peaktype(nothing, [2], [NaN, 0.0, NaN, -0.0, NaN]) === :maxima

            # every peak is both
            @test_throws ArgumentError resolve_peaktype(nothing, [2], [NaN, 1, NaN, 2, 3, 2])
            @test_throws ArgumentError resolve_peaktype(nothing, [1, 3, 5], [5, NaN, 1, NaN, 3])
        end

        @testset "explicit" begin
            @test resolve_peaktype(:maxima, maxs, x) === :maxima
            @test resolve_peaktype(:minima, mins, x) === :minima

            # needed when every peak is both
            @test resolve_peaktype(:maxima, [1, 3, 5], [5, NaN, 1, NaN, 3]) === :maxima
            @test resolve_peaktype(:minima, [1, 3, 5], [5, NaN, 1, NaN, 3]) === :minima

            # the first peak doesn't match `peaktype`
            @test_throws ArgumentError resolve_peaktype(:minima, maxs, x)
            @test_throws ArgumentError resolve_peaktype(:maxima, mins, x)
            @test_throws ArgumentError resolve_peaktype(:maxima, [2], [0, 1, 2])
            @test_throws ArgumentError resolve_peaktype(:minima, [2], [0, 1, 2])
        end
    end

    @testset "pks_peaktype" begin
        # no `pks.peaktype`
        @test pks_peaktype(nothing, :minima) == :minima
        # no `peaktype` keyword
        @test pks_peaktype(:minima, nothing) == :minima
        # matching `peaktype` keyword
        @test pks_peaktype(:minima, :minima) == :minima
        # `peaktype` keyword doesn't match `pks.peaktype`
        @test_throws ArgumentError pks_peaktype(:minima, :maxima)
    end

    @testset "addfields" begin
        # no `peaktype`
        @test addfields((; a=1, b=2), Val((:c,)), (3,)) == (; a=1, b=2, c=3)
        # `peaktype` is moved to be last
        @test addfields((; a=1, peaktype=:minima, b=2), Val((:c, :d)), (3, 4)) ==
            (; a=1, b=2, c=3, d=4, peaktype=:minima)
    end
end
