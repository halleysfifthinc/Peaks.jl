"""
    peakwidths(indices, y, proms; [strict=true, relheight=0.5, peaktype, min, max]) -> (indices, widths, ledge, redge)
    peakwidths(pks::NamedTuple; [strict=true, relheight=0.5, peaktype, min, max]) -> NamedTuple

Calculate the widths of peak `indices` in `y` at a reference level based on `proms` and
`relheight`, and removing peaks with widths less than `min` and/or greater than
`max`. Returns the peaks, widths, and the left and right edges at the reference level.

Peak width is the distance between the signal crossing a reference level before and after
the peak. Signal crossings are linearly interpolated between indices. The reference level is
the difference between the peak height and `relheight` times the peak prominence. Width
cannot be calculated for a `NaN` or `missing` prominence.

If a NamedTuple `pks` is given, a new NamedTuple is returned with filtered copies of fields
from `pks`. `pks` must have `:indices`, `:heights`, and `:proms` fields. If `pks` has
`:widths` and `:edges` fields, they will not be recalculated, but filtered only. Any
remaining fields will be copied unmodified.

If `strict == true`, the width for a peak with a gap in the signal (e.g. `NaN`, `missing`)
at the reference level will match the gap (e.g. `NaN` for `NaN`, etc.). Otherwise, the
signal crossing will be linearly interpolated between the edges of the gap.

The type of peak (maxima or minima) is normally guessed based on `indices` and `y`, but the
peak type may be ambiguous for `indices` found with `strict == false`. Use the optional
`peaktype` keyword to manually specify the type of peak as `:maxima` or `:minima`. An
`ArgumentError` is thrown if the (manual) peak type doesn't match the first peak, if the
peak type can't be guessed for a non-constant `y` (ignoring `NaN`/`missing` values), or if
the `peaktype` keyword was given and it disagrees with `pks.peaktype`.

See also: [`peakwidths!`](@ref), [`peakproms`](@ref), [`findmaxima`](@ref)

# Examples
```jldoctest
julia> y = Float64[0,5,2,2,3,3,1,4,0];

julia> pks = findmaxima(y) |> peakproms!(;max=2);

julia> peakwidths(pks)
(indices = [5], heights = [3.0], data = [0.0, 5.0, 2.0, 2.0, 3.0, 3.0, 1.0, 4.0, 0.0], proms = [1.0], widths = [1.75], edges = [(4.5, 6.25)], peaktype = :maxima)

julia> y[4] = NaN;

julia> peakwidths(pks.indices, y, pks.proms)
([5], [NaN], [NaN], [6.25])

julia> peakwidths(pks.indices, y, pks.proms; strict=false)
([5], [2.25], [4.0], [6.25])
```
"""
function peakwidths(
    peaks::AbstractVector{Int}, x::AbstractVector, proms::AbstractVector;
    strict=true, relheight=0.5, min=nothing, max=nothing, peaktype=nothing
)
    if !isnothing(min) || !isnothing(max)
        _peaks = copy(peaks)
        _proms = copy(proms)
    else
        # peaks will not be modified
        _peaks = peaks
        _proms = proms
    end
    peakwidths!(_peaks, x, _proms; strict=strict, relheight=relheight,
        min=min, max=max, peaktype=peaktype)
end

peakwidths(pks::NamedTuple; kwargs...) = peakwidths!(deepcopy(pks); kwargs...)

"""
    peakwidths(; [strict, relheight, peaktype, min, max]) -> Function

Create a function, `f(pks::NamedTuple)`, that calculates and filters the peak widths of a
copy of its argument, `pks`, using any given keyword arguments.

# Examples
```jldoctest
julia> findmaxima([0,5,2,3,3,1,4,0]) |> peakproms() |> peakwidths(; min=1.5)
(indices = [4], heights = [3], data = [0, 5, 2, 3, 3, 1, 4, 0], proms = Union{Missing, Int64}[1], widths = Union{Missing, Float64}[1.75], edges = Tuple{Union{Missing, Float64}, Union{Missing, Float64}}[(3.5, 5.25)], peaktype = :maxima)
```
"""
peakwidths(; kwargs...) = function _curried_peakwidths(pks)
    return peakwidths(pks; kwargs...)
end

function _inner_widthscalcloop!(op::O, cmp::C, x::AbstractVector{T}, peaks::AbstractVector{Int}, proms::AbstractVector{P}, ledge::AbstractVector{V}, redge::AbstractVector{V}, relheight::U, _bad, fst, lst, strict::Bool) where {O,C,T,P,V,U}
    for i in eachindex(peaks, ledge, redge)
        prom = proms[i]
        if ismissing(prom) || isnan(prom)
            redge[i] = _bad
            ledge[i] = _bad
        else
            ht = op(x[peaks[i]], relheight * prom)
            lo = findprev(v -> !ismissing(v) && cmp(v, ht), x, peaks[i])
            hi = findnext(v -> !ismissing(v) && cmp(v, ht), x, peaks[i])

            if !strict
                if !isnothing(lo)
                    lo1 = findnext(v -> !ismissing(v) && cmp(ht, v), x, lo + 1)
                    @assert !isnothing(lo1)
                    lo += (ht - x[lo]) / (x[lo1] - x[lo]) * (lo1 - lo)
                end
                if !isnothing(hi)
                    hi1 = findprev(v -> !ismissing(v) && cmp(ht, v), x, hi - 1)
                    @assert !isnothing(hi1)
                    hi -= (ht - x[hi]) / (x[hi1] - x[hi]) * (hi - hi1)
                end
            else
                !isnothing(lo) && (lo += (ht - x[lo]) / (x[lo+1] - x[lo]))
                !isnothing(hi) && (hi -= (ht - x[hi]) / (x[hi-1] - x[hi]))
            end
            redge[i] = something(hi, lst)
            ledge[i] = something(lo, fst)
        end
    end

    return nothing
end

"""
    peakwidths!(indices, y; [strict=true, relheight=0.5, peaktype, min, max]) -> (indices, widths, ledge, redge)
    peakwidths!(pks::NamedTuple; [strict=true, relheight=0.5, peaktype, min, max]) -> NamedTuple

Calculate the widths of peak `indices` in `y` at a reference level based on `proms` and
`relheight`, removing peaks with widths less than `min` and/or greater than `max`.
Returns the modified peaks, widths, and the left and right edges at the reference level.
`proms` will be modified if `min` or `max` is specified.

If a NamedTuple `pks` is given, a new NamedTuple is returned with the same fields (references)
from `pks`. `pks` must have `:indices`, `:heights`, and `:proms` fields. If `pks` has
`:widths` and `:edges` fields, they will not be recalculated, but filtered only. Any
remaining fields will be copied unmodified.

The type of peak (maxima or minima) is normally guessed based on `indices` and `y`, but the
peak type may be ambiguous for `indices` found with `strict == false`. Use the optional
`peaktype` keyword to manually specify the type of peak as `:maxima` or `:minima`. An
`ArgumentError` is thrown if the (manual) peak type doesn't match the first peak, if the
peak type can't be guessed for a non-constant `y` (ignoring `NaN`/`missing` values), or if
the `peaktype` keyword was given and it disagrees with `pks.peaktype`.

See also: [`peakwidths`](@ref), [`peakproms`](@ref), [`findmaxima`](@ref)

# Examples
```jldoctest ; filter = r"(\\d*)\\.(\\d{3})\\d*" => s"\\1.\\2***"
julia> pks = findmaxima(Float64[0,5,2,2,3,3,1,4,0]) |> peakproms!();

julia> peakwidths!(pks; min=1)
(indices = [2, 5], heights = [5.0, 3.0], data = [0.0, 5.0, 2.0, 2.0, 3.0, 3.0, 1.0, 4.0, 0.0], proms = [5.0, 1.0], widths = [1.333, 1.75], edges = [(1.5, 2.833), (4.5, 6.25)], peaktype = :maxima)

julia> peakwidths!(pks.indices, pks.data, pks.proms; min=1)
([2, 5], [1.333, 1.75], [1.5, 4.5], [2.833, 6.25])
```
"""
function peakwidths!(
    peaks::AbstractVector{Int}, x::AbstractVector{T}, proms::AbstractVector{U};
    strict=true, relheight=0.5, min=nothing, max=nothing, peaktype=nothing
) where {T,U}
    if !isnothing(min) && !isnothing(max)
        min < max || throw(ArgumentError("Keyword `min` must be less than `max`"))
    end
    all(∈(eachindex(x)), peaks) ||
        throw(ArgumentError("peaks contains invalid indices to x"))
    maxima = resolve_peaktype(peaktype, peaks, x) === :maxima

    V1 = promote_type(T, U)
    _bad = Missing <: V1 ? missing : float(Int)(NaN)

    V = promote_type(V1, float(Int))
    isempty(peaks) && return empty(peaks), empty(proms, V), empty(proms, V), empty(proms, V)

    ledge = similar(proms, V)
    redge = similar(proms, V)
    widths = similar(proms, V)

    if strict
        lst, fst = _bad, _bad
    else
        lst = lastindex(x)
        fst = firstindex(x)
    end

    if maxima
        _inner_widthscalcloop!(-, ≤, x, peaks, proms, ledge, redge, relheight, _bad, fst, lst, strict)
    else
        _inner_widthscalcloop!(+, ≥, x, peaks, proms, ledge, redge, relheight, _bad, fst, lst, strict)
    end

    widths .= redge .- ledge

    if !isnothing(min) || !isnothing(max)
        lo = something(min, zero(eltype(widths)))
        hi = something(max, typemax(Base.nonmissingtype(eltype(widths))))
        matched = findall(x -> !ismissing(x) && !(lo ≤ x ≤ hi), widths)
        deleteat!(peaks, matched)
        deleteat!(proms, matched)
        deleteat!(ledge, matched)
        deleteat!(redge, matched)
        deleteat!(widths, matched)
    end

    return peaks, widths, ledge, redge
end

function peakwidths!(pks::NamedTuple;
    strict=true, relheight=0.5, min=nothing, max=nothing, peaktype=nothing
)
    !hasproperty(pks, :proms) && throw(ArgumentError(
        "Argument `pks` is expected to have prominences (`:proms`) already calculated. \nExample fix: `peakwidths!(peakproms!(pks))`"))
    if xor(hasproperty(pks, :widths), hasproperty(pks, :edges))
        hasproperty(pks, :widths) ?
            throw(ArgumentError("Argument `pks` has property `:widths`, but not field `:edges`. As functions from Peaks.jl only ever add both, this implies unexpected tampering with the peaks provided. To avoid unexpected behaviour, this is an error." )) :
            throw(ArgumentError("Argument `pks` has property `:edges`, but not field `:widths`. As functions from Peaks.jl only ever add both, this implies unexpected tampering with the peaks provided. To avoid unexpected behaviour, this is an error." ))
    end
    peaktype = pks_peaktype(get(pks, :peaktype, nothing), peaktype)
    if !hasproperty(pks, :widths)
        # Wait to filter until after merging `pks`
        _, widths, leftedges, rightedges = peakwidths(pks.indices, pks.data, pks.proms;
            relheight, strict, peaktype)
        pks = addfields(pks, Val((:widths, :edges)),
            (widths, collect(zip(leftedges, rightedges))))
    end
    filterpeaks!(pks, :widths; min, max)
    return pks
end

"""
    peakwidths!(; [strict, relheight, peaktype, min, max]) -> Function

Create a function, `f(pks::NamedTuple)`, that calculates and filters (mutates) the peak
widths and other fields of its argument, `pks`, using any given keyword arguments.

# Examples
```jldoctest
julia> findmaxima([0,5,2,3,3,1,4,0]) |> peakproms!() |> peakwidths!(; min=1.5)
(indices = [4], heights = [3], data = [0, 5, 2, 3, 3, 1, 4, 0], proms = Union{Missing, Int64}[1], widths = Union{Missing, Float64}[1.75], edges = Tuple{Union{Missing, Float64}, Union{Missing, Float64}}[(3.5, 5.25)], peaktype = :maxima)
```
"""
peakwidths!(; kwargs...) = function _curried_peakwidths!(pks)
    return peakwidths!(pks; kwargs...)
end

