module Peaks

using SIMD: SIMD, Vec, VecTypes, vload, bitmask

export argmaxima, simplemaxima, argminima, simpleminima, maxima, minima, findmaxima,
    findminima, findnextmaxima, findnextminima, peakproms, peakproms!, peakwidths,
    peakwidths!, peakheights, peakheights!, findpeaks, ismaxima, isminima, isplateau,
    filterpeaks!, plotpeaks, plotpeaks!, peaksplot, peaksplot!

include("simple.jl")
include("minmax.jl")
include("utils.jl")
include("peakprom.jl")
include("peakwidth.jl")
include("peakheight.jl")

function __init__()
    Base.Experimental.register_error_hint(MethodError) do io, exc, argtypes, kwargs
        if (exc.f === simplemaxima || exc.f === simpleminima) && eltype(argtypes[1]) >: Missing
            if exc.f === simplemaxima
                cmp = "max"
            else
                cmp = "min"
            end
            printstyled(io, "\nsimple$(cmp)ima"; color=:cyan)
            print(io, " does not support vectors with ")
            printstyled(io, "missing"; color=:cyan)
            print(io, "s. Use the ")
            printstyled(io, "arg$(cmp)ima"; color=:cyan)
            print(io, " function to find $(cmp)ima when ")
            printstyled(io, "missing"; color=:cyan)
            print(io, "s are present.")
        elseif exc.f === plotpeaks || exc.f === plotpeaks!
            print(io, "\n")
            printstyled(io, "plotpeaks"; color=:cyan)
            print(io, " requires ")
            printstyled(io, "Plots.jl"; color=:cyan)
            print(io, " to be loaded. Run ")
            printstyled(io, "`using Plots`"; color=:cyan)
            print(io, " before calling ")
            printstyled(io, "plotpeaks"; color=:cyan)
            print(io, ".")
        elseif exc.f === peaksplot || exc.f === peaksplot!
            print(io, "\n")
            printstyled(io, "peaksplot"; color=:cyan)
            print(io, " requires a ")
            printstyled(io, "Makie.jl"; color=:cyan)
            print(io, " backend to be loaded. Run e.g. ")
            printstyled(io, "`using CairoMakie`"; color=:cyan)
            print(io, " before calling ")
            printstyled(io, "peaksplot"; color=:cyan)
            print(io, ".")
        end
    end
end

"""
    plotpeaks([x,] y, indices; show_prominences=true, show_widths=true, kwargs...)
    plotpeaks([x,] pks::NamedTuple; show_prominences=true, show_widths=true, kwargs...)
    plotpeaks!(plt, [x,] y, indices; show_prominences=true, show_widths=true, kwargs...)
    plotpeaks!(plt, [x,] pks::NamedTuple; show_prominences=true, show_widths=true, kwargs...)

Plot the peaks of a line; optionally, also show the reference level for each peak's
prominence, and the left/right bounds of each peak's width. This is a Plots.jl recipe.

See also: [`findmaxima`](@ref), [`peakproms`](@ref), [`peakwidths`](@ref)

#### Keyword arguments:
- `proms`: The prominence of each peak. The `proms` keyword will be ignored if a `pks::NamedTuple` is given and has a defined `proms` property.
- `edges`: The edges of each peak. Can either be a zipped vector of left and right
  edges (e.g. `[(4.5, 6.25)]`) or a tuple of the left and right edges vectors (e.g. `([4.5],
  [6.25])`). The `edges` keyword will be ignored if a `pks::NamedTuple` is given and has a defined `edges` property.
- `peaktype`: The type of peak (maxima or minima) is normally guessed based on `indices` and
  `y`, but the peak type may be ambiguous for `indices` found with `strict == false`. Use
  the optional `peaktype` keyword to manually specify the type of peak as `:maxima` or
  `:minima`. An `ArgumentError` is thrown if the (manual) peak type doesn't match the first
  peak, if the peak type can't be guessed for a non-constant `y` (ignoring `NaN`/`missing`
  values), or if the `peaktype` keyword was given and it disagrees with `pks.peaktype`.

"""
function plotpeaks end
function plotpeaks! end
@doc (@doc plotpeaks) plotpeaks!

function peaksplot end
function peaksplot! end

end # module Peaks
