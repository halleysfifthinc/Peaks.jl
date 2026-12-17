_smallwerr(w) = throw(DomainError(w,"window size `w` must be greater than zero"))

function findnextextrema(cmp::F, x::AbstractVector{T}, i::Int, w::Int, strict::Bool) where {F,T}
    w > 0 || _smallwerr(w)
    strict && i - w < firstindex(x) && (i = w + 1) # First peak can't be closer than w
    maxlast = strict ? lastindex(x) - w : lastindex(x)

    while i ≤ maxlast
        peak = true
        xi = x[i]
        # @show i, xi
        if ismissing(xi) || isnan(xi)
            i = something(findnext(p -> !isnan(p) & !ismissing(p), x, i+1), lastindex(x)+1)
        else
            hi = min(i+w,lastindex(x))
            lo = max(firstindex(x),i-w)
            for j in lo:hi
                j === i && continue
                # @show lo, j, hi
                xj = x[j]
                if coalesce(cmp(xi, xj), strict) || (strict && isnan(xj))
                    peak &= false
                    i = j > i ? j : i + 1
                    break # No reason to continue checking if the rest of the elements qualify
                elseif !ismissing(xj) && xi == xj # potential plateau
                    k = findnext(p -> ismissing(p) || xi != p, x, j+1)
                    # @show i, j, k
                    if strict
                        # @show !isnothing(k) && i-1 ≥ firstindex(x)
                        if !isnothing(k) && i-1 ≥ firstindex(x)
                            xi1 = x[i-1]
                            xk = x[k::Int]
                            # @show xi1, xk
                            # @show k < i
                            # @show k ≥ hi, !ismissing(xi1), !isnan(xi1), cmp(xi1, xi), !ismissing(xk), !isnan(xk), cmp(xk, xi)
                            if k::Int < i
                                # elements of equal value are allowed within x[i-w:i+w] when
                                # `strict == true` (as long as the immediately previous
                                # element is less than `x[i]`, etc as tested on the next
                                # line)
                                continue
                            elseif k::Int ≥ hi && !ismissing(xi1) && !isnan(xi1) && cmp(xi1, xi) &&
                                !ismissing(xk) && !isnan(xk) && cmp(xk, xi)
                                # plateau is confirmed:
                                #   - longer than window (not necessary by definition, but
                                #     necessary for fastpath)
                                #   - begins and ends with elements less than the current
                                return i
                            else
                                peak &= false
                                i = k::Int > i ? k::Int : i+1
                                break
                            end
                        else
                            peak &= false
                            i = isnothing(k) ? lastindex(x)+1 :
                                                    k > i ? k : i + 1
                            break
                        end
                    else
                        xk = isnothing(k) ? NaN : x[k::Int]
                        xi1 = i-1 ≥ firstindex(x) ? x[i-1] : NaN
                        if something(k, lastindex(x)+1) ≥ hi &&
                            (ismissing(xi1) || isnan(xi1) || cmp(xi1, xi)) &&
                            (ismissing(xk) || isnan(xk) || cmp(xk, xi))
                            return i
                        elseif !isnothing(k)
                            if k::Int > i
                                peak &= false
                                i = k::Int
                                break
                            end
                        else
                            peak &= false
                            i = lastindex(x)+1
                            break
                        end
                    end
                end
            end
            peak && return i
        end
    end

    return lastindex(x) + 1
end

"""
    findnextmaxima(y, i[, w=1; strict=true]) -> Int

Find the index of the next maxima in `y` after or including `i`, where the maxima `i` is
either the maximum of `y[i-w:i+w]` or the first index of a plateau. Returns `lastindex(y) +
1` if no maxima occur after `i`.

A plateau is defined as a maxima with consecutive equal (`==`) maximal values which
are bounded by lesser values immediately before and after the consecutive maximal values.

When `strict == true`, no elements in `y[i-w:i+w]` may be `missing` or `NaN`, and the bounds
of a plateau must exist. For `strict == false`, a maxima is the maximum of all non-`NaN` or
`missing` elements in `y[i-w:i+w]`, and plateau bounds are assumed to exist (i.e. `missing`,
`NaN`, or either end of the array, `y[begin-1]` or `y[end+1]`, may be treated as the bounds
of a plateau).

See also: [`argmaxima`](@ref)

# Examples
```jldoctest
julia> findnextmaxima([0,2,0,1,1,0], 2)
2

julia> findnextmaxima([0,2,0,1,1,0], 3)
4

```
"""
findnextmaxima(x, i, w=1; strict=true) = findnextextrema(<, x, i, w, strict)

"""
    argmaxima(y[, w=1; strict=true]) -> Vector{Int}

Find the indices of local maxima in `y`, where each maxima `i` is either the maximum of
`y[i-w:i+w]` or the first index of a plateau.

A plateau is defined as a maxima with consecutive equal (`==`) maximal values which
are bounded by lesser values immediately before and after the consecutive maximal values.

When `strict == true`, no elements in `y[i-w:i+w]` may be `missing` or `NaN`, and the bounds
of a plateau must exist. For `strict == false`, a maxima is the maximum of all non-`NaN` or
`missing` elements in `y[i-w:i+w]`, and plateau bounds are assumed to exist (i.e. `missing`,
`NaN`, or either end of the array, `y[begin-1]` or `y[end+1]`, may be treated as the bounds
of a plateau).

See also: [`findmaxima`](@ref), [`findnextmaxima`](@ref), [`argminima`](@ref)

# Examples
```jldoctest
julia> argmaxima([0,2,0,1,1,0])
2-element Vector{Int64}:
 2
 4

julia> argmaxima([2,0,1,1])
Int64[]

julia> argmaxima([2,0,1,1]; strict=false)
2-element Vector{Int64}:
 1
 3
```
"""
function argmaxima(
    x::AbstractVector{T}, w::Int=1; strict::Bool=true
) where T
    w > 0 || _smallwerr(w)

    i = strict ? w + firstindex(x) : firstindex(x)
    i = findnextmaxima(x, i, w; strict=strict)

    if typeof(axes(x,1)) <: AbstractUnitRange && length(x) > 48
        ppks = BitVector(undef, length(x))
        fill!(ppks, false)
        ioffs = firstindex(x)-1

        while i ≤ lastindex(x)
            ppks[i-ioffs] = true
            i = findnextmaxima(x, i+w+1, w; strict=strict)
        end

        return findall_offset(ppks, -ioffs)
    else
        pks = Int[]
        while i ≤ lastindex(x)
            push!(pks, i)
            i = findnextmaxima(x, i+w+1, w; strict=strict)
        end

        return pks
    end
end

"""
    simplemaxima(y) -> Vector{Int}

Find the indices of local maxima in `y`, where each maxima `i` is greater than both adjacent
elements or is the first index of a plateau.

A plateau is defined as a maxima with consecutive equal (`==`) maximal values which
are bounded by lesser values immediately before and after the plateau.

This function is semantically equivalent to `argmaxima(y, w=1; strict=true)`, but is
faster because of its simplified set of features. (The difference in speed scales with
`length(y)`; for input arrays longer than 5k elements, `argmaxima` is roughly 7x slower.)

Vectors with `missing`s are not supported by `simplemaxima`, use `argmaxima` if this is
needed.

See also: [`argmaxima`](@ref)

# Examples
```julia-repl
julia> simplemaxima([0,2,0,1,1,0])
2-element Vector{Int64}:
 2
 4

julia> argmaxima([0,2,0,1,1,0])
2-element Vector{Int64}:
 2
 4

julia> simplemaxima([2,0,1,1])
Int64[]

julia> @btime simplemaxima(y) setup=(y = repeat([0,1]; outer=100));
  269.865 ns (3 allocations: 1.00 KiB)

julia> @btime argmaxima(y) setup=(y = repeat([0,1]; outer=100));
  748.780 ns (3 allocations: 1.00 KiB)
```
"""
simplemaxima(x::AbstractVector) = _simpleextrema(simplemaxima, <, x)

"""
    maxima(y[, w=1; strict=true]) -> Vector{eltype(y)}

Find the values of local maxima in `y`, where each maxima `i` is either the maximum of
`y[i-w:i+w]` or the first index of a plateau.

A plateau is defined as a maxima with consecutive equal (`==`) maximal values which
are bounded by lesser values immediately before and after the consecutive maximal values.

See also: [`argmaxima`](@ref), [`findnextmaxima`](@ref), [`minima`](@ref)
"""
function maxima(
    x::AbstractVector{T}, w::Int=1; strict::Bool=true
) where T
    idxs = argmaxima(x, w; strict=strict)
    return x[idxs]
end

"""
    findmaxima(y[, w=1; strict=true]) -> (;indices, heights, data, peaktype)

Find the indices and values of local maxima in `y`, where each maxima `i` is
either the maximum of `y[i-w:i+w]` or the first index of a plateau.

Returns a `NamedTuple` contains the fields `indices`, `heights`, `data`, `peaktype`, which are
equivalent to `heights = data[indices]`. The `data` field is a reference (not a copy) to
the argument `y`.

A plateau is defined as a maxima with consecutive equal (`==`) maximal values which
are bounded by lesser values immediately before and after the consecutive maximal values.

See also: [`argmaxima`](@ref), [`findnextmaxima`](@ref), [`findminima`](@ref)

# Examples
```jldoctest
julia> pks = findmaxima([1,5,1,3,2])
(indices = [2, 4], heights = [5, 3], data = [1, 5, 1, 3, 2], peaktype = :maxima)
```
"""
function findmaxima(x, w::Int=1; strict::Bool=true)
    idxs = argmaxima(x, w; strict=strict)
    return (;indices=idxs, heights=x[idxs], data=x, peaktype=:maxima)
end

"""
    findnextminima(y, i[, w=1, strict=true]) -> Int

Find the index of the next minima in `y`, after or including `i`, where the minima `i` is
either the minimum of `y[i-w:i+w]` or the first index of a plateau. Returns `lastindex(y) +
1` if no minima occur after `i`.

A plateau is defined as a minima with consecutive equal (`==`) minimal values which
are bounded by greater values immediately before and after the consecutive minimal values.

When `strict == true`, no elements in `y[i-w:i+w]` may be `missing` or `NaN`, and the bounds
of a plateau must exist. For `strict == false`, a minima is the minimum of all non-`NaN` or
`missing` elements in `y[i-w:i+w]`, and plateau bounds are assumed to exist (i.e. `missing`,
`NaN`, or either end of the array, `y[begin-1]` or `y[end+1]`, may be treated as the bounds
of a plateau).

See also: [`argminima`](@ref)

# Examples
```jldoctest
julia> findnextminima([3,2,3,1,1,3], 2)
2

julia> findnextminima([3,2,3,1,1,3], 3)
4

```
"""
findnextminima(x, i, w=1; strict=true) = findnextextrema(>, x, i, w, strict)

"""
    argminima(y[, w=1; strict=false]) -> Vector{Int}


Find the indices of local minima in `y`, where each minima `i` is either the minimum of
`y[i-w:i+w]` or the first index of a plateau.

A plateau is defined as a minima with consecutive equal (`==`) minimal values which
are bounded by greater values immediately before and after the consecutive minimal values.

When `strict == true`, no elements in `y[i-w:i+w]` may be `missing` or `NaN`, and the bounds
of a plateau must exist. For `strict == false`, a minima is the minimum of all non-`NaN` or
`missing` elements in `y[i-w:i+w]`, and plateau bounds are assumed to exist (i.e. `missing`,
`NaN`, or either end of the array, `y[begin-1]` or `y[end+1]`, may be treated as the bounds
of a plateau).

See also: [`findminima`](@ref), [`findnextminima`](@ref)

# Examples
```jldoctest
julia> argminima([3,2,3,1,1,3])
2-element Vector{Int64}:
 2
 4

julia> argminima([2,3,1,1])
Int64[]

julia> argminima([2,3,1,1]; strict=false)
2-element Vector{Int64}:
 1
 3
```
"""
function argminima(
    x::AbstractVector{T}, w::Int=1; strict::Bool=true
) where T
    w > 0 || _smallwerr(w)

    i = strict ? w + firstindex(x) : firstindex(x)
    i = findnextminima(x, i, w; strict=strict)

    if typeof(axes(x,1)) <: AbstractUnitRange && length(x) > 48
        ppks = BitVector(undef, length(x))
        fill!(ppks, false)
        ioffs = firstindex(x)-1

        while i ≤ lastindex(x)
            ppks[i-ioffs] = true
            i = findnextminima(x, i+w+1, w; strict=strict)
        end

        return findall_offset(ppks, -ioffs)
    else
        pks = Int[]
        while i ≤ lastindex(x)
            push!(pks, i)
            i = findnextminima(x, i+w+1, w; strict=strict)
        end

        return pks
    end
end

"""
    simpleminima(y) -> Vector{Int}

Find the indices of local minima in `y`, where each minima `i` is less than both adjacent
elements or is the first index of a plateau.

A plateau is defined as a minima with consecutive equal (`==`) minimal values which
are bounded by greater values immediately before and after the plateau.

This function is semantically equivalent to `argminima(y, w=1; strict=true)`, but is faster
because of its simplified set of features. (The difference in speed scales with `length(y)`;
for input arrays longer than 5k elements, `argmaxima` is roughly 7x slower.)

Vectors with `missing`s are not supported by `simpleminima`, use `argminima` if this is
needed.

See also: [`argminima`](@ref)

# Examples
```julia-repl
julia> simpleminima([3,2,3,1,1,3])
2-element Vector{Int64}:
 2
 4

julia> argminima([3,2,3,1,1,3])
2-element Vector{Int64}:
 2
 4

julia> simpleminima([2,3,1,1])
Int64[]

julia> @btime simpleminima(y) setup=(y = repeat([0,1]; outer=100));
  280.362 ns (3 allocations: 1.00 KiB)

julia> @btime argminima(y) setup=(y = repeat([0,1]; outer=100));
  823.634 ns (3 allocations: 1.00 KiB)
```
"""
simpleminima(x::AbstractVector) = _simpleextrema(simpleminima, >, x)

"""
    minima(y[, w=1; strict=true]) -> Vector{eltype(y)}

Find the values of local minima in `y`, where each minima `i` is either the minimum of
`y[i-w:i+w]` or the first index of a plateau.

A plateau is defined as a minima with consecutive equal (`==`) minimal values which
are bounded by greater values immediately before and after the consecutive minimal values.

See also: [`argminima`](@ref), [`findnextminima`](@ref)
"""
function minima(
    x::AbstractVector{T}, w::Int=1; strict::Bool=true
) where T
    idxs = argminima(x, w; strict=strict)
    return x[idxs]
end

"""
    findminima(y[, w=1; strict=true]) -> (;indices, heights, data, peaktype)

Find the indices and values of local minima in `y`, where each minima `i` is
either the minimum of `y[i-w:i+w]` or the first index of a plateau.

Returns a `NamedTuple` contains the fields `indices`, `heights`, `data`, `peaktype`, which are
equivalent to `heights = data[indices]`. The `data` field is a reference (not a copy) to
the argument `y`.

A plateau is defined as a minima with consecutive equal (`==`) minimal values which
are bounded by greater values immediately before and after the consecutive minimal values.

See also: [`argminima`](@ref), [`findnextminima`](@ref)

# Examples
```jldoctest
julia> valleys = findminima([1,5,1,3,2])
(indices = [3], heights = [1], data = [1, 5, 1, 3, 2], peaktype = :minima)
```
"""
function findminima(x, w::Int=1; strict::Bool=true)
    idxs = argminima(x, w; strict=strict)
    return (;indices=idxs, heights=x[idxs], data=x, peaktype=:minima)
end

const MinMaxTuple = Union{
    NamedTuple{(:min, :max)},
    NamedTuple{(:max,)},
    NamedTuple{(:min,)},
    }

"""
    findpeaks(y[, w=1; strict=true, heights, proms, widths, relheight]) -> NamedTuple

Find the maximal peaks and peak characteristics in `y`, and filter by the requirements given
for each peak characteristic (height, prominence, etc.).

Peak characteristic keywords (e.g. `proms`, etc) must be a `NamedTuple` with `min` and/or
`max` fields.

See the [`peakwidths`](@ref) docstring for an explanation of the `relheight` keyword.

See also: [`findmaxima`](@ref), [`peakheights`](@ref), [`peakproms`](@ref), [`peakwidths`](@ref)

# Examples
```jldoctest ; filter = r"(\\d*)\\.(\\d{3})\\d*" => s"\\1.\\2***"
julia> pks = findpeaks(Float64[0,5,2,2,3,3,1,4,0])
(indices = [2, 5, 8], heights = [5.0, 3.0, 4.0], data = [0.0, 5.0, 2.0, 2.0, 3.0, 3.0, 1.0, 4.0, 0.0], proms = [5.0, 1.0, 3.0], widths = [1.333, 1.75, 0.875], edges = [(1.5, 2.833), (4.5, 6.25), (7.5, 8.375)], peaktype = :maxima)

julia> pks = findpeaks(Float64[0,5,2,2,3,3,1,4,0]; proms=(;max=3), widths=(;min=1.5))
(indices = [5], heights = [3.0], data = [0.0, 5.0, 2.0, 2.0, 3.0, 3.0, 1.0, 4.0, 0.0], proms = [1.0], widths = [1.75], edges = [(4.5, 6.25)], peaktype = :maxima)
```
"""
function findpeaks(x, w::Int=1;
    strict::Bool=true, relheight=0.5,
    heights::MinMaxTuple=(;min=nothing,max=nothing),
    proms::MinMaxTuple=(;min=nothing,max=nothing),
    widths::MinMaxTuple=(;min=nothing,max=nothing),
)
    if !(heights isa NamedTuple{(:min,:max)})
        heights = merge((;min=nothing,max=nothing), heights)
    end
    if !(proms isa NamedTuple{(:min,:max)})
        proms = merge((;min=nothing,max=nothing), proms)
    end
    if !(widths isa NamedTuple{(:min,:max)})
        widths = merge((;min=nothing,max=nothing), widths)
    end

    return findmaxima(x, w; strict) |>
        peakheights!(;heights...) |>
        peakproms!(;strict, proms...) |>
        peakwidths!(;strict, relheight, widths...)
end

