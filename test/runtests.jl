using Peaks
using Test, Aqua, ExplicitImports, ReferenceTests, ImageIO
@static  if isempty(VERSION.prerelease)
    using JET
end
using OffsetArrays

@testset verbose=true "Peaks" begin
    @testset "Aqua tests" begin
        Aqua.test_all(Peaks)
    end
    @testset "Explicit and public imports" begin
        @test check_no_implicit_imports(Peaks; ignore=(
            Symbol("@recipe"), Symbol("@series"), Symbol("@shorthands")
            )) === nothing
        @test check_no_stale_explicit_imports(Peaks) === nothing
        @test check_all_explicit_imports_via_owners(Peaks) === nothing


        @static if VERSION < v"1.11"
            @test check_all_qualified_accesses_are_public(Peaks; ignore=(
                :_overflowind, :_blsr, :_toind, # for findall_offset function
                :Experimental, :register_error_hint, :argument_names, # should be public
                :VecTypes, # from SIMD
                :Fix2, :depwarn,
                :filter, # Iterators.filter
                )) === nothing
        else
            @test check_all_qualified_accesses_are_public(Peaks; ignore=(
                :_overflowind, :_blsr, :_toind, # for findall_offset function
                :Experimental, :register_error_hint, :argument_names, # should be public
                :VecTypes, # from SIMD
                )) === nothing
        end
    end
    @static if isempty(VERSION.prerelease)
        @testset "JET inference tests" begin
            JET.test_package(Peaks; target_modules=(Peaks,))
        end
    end

    include("simd.jl")
    include("minmax.jl")
    include("peakprom.jl")
    include("peakwidth.jl")
    include("peakheight.jl")

    @testset "Error hints" begin
        @test_throws MethodError simplemaxima([missing, 1.0, missing])
        @test_throws "does not support vectors" simplemaxima([missing, 1.0, missing])
        @test_throws MethodError simpleminima([missing, 1.0, missing])
        @test_throws "does not support vectors" simpleminima([missing, 1.0, missing])
        @test_throws MethodError plotpeaks([1.0, 2.0, 1.0], [2])
        @test_throws r"requires .* loaded" plotpeaks([1.0, 2.0, 1.0], [2])
        @test_throws MethodError plotpeaks!(nothing, [1.0, 2.0, 1.0], [2])
        @test_throws r"requires .* loaded" plotpeaks!(nothing, [1.0, 2.0, 1.0], [2])
        @test_throws MethodError peaksplot([1.0, 2.0, 1.0], [2])
        @test_throws r"requires .* loaded" peaksplot([1.0, 2.0, 1.0], [2])
        @test_throws MethodError peaksplot!(nothing, [1.0, 2.0, 1.0], [2])
        @test_throws r"requires .* loaded" peaksplot!(nothing, [1.0, 2.0, 1.0], [2])
    end

    using Plots, CairoMakie
    include("plotting.jl")
    include("utils.jl")
end
