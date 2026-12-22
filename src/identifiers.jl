# Only constructors and explicit ID queries use this mapping. All numerical
# kernels use compact row indices, with row zero reserved for no contribution.
struct LevelIndex{V,D,U}
    labels::V
    rows::D
    unknown::U
end
index_for(p::AbstractPrecision) = LevelIndex(Base.OneTo(nlevels_for(p)),nothing,0)

"""External identifiers in the row order of a precision or fitted effect."""
level_ids(p::AbstractPrecision) = index_for(p).labels

valid_id(x) = x isa Real && isfinite(x)
absent_id(x,unknown) = ismissing(x) || (!ismissing(unknown) && x == unknown)
idkey(x) = iszero(x) ? zero(x) : x

function level_index(ids,n,unknown)
    ismissing(unknown) || valid_id(unknown) || throw(ArgumentError("unknown must be a finite number or missing"))
    if isnothing(ids)
        if !ismissing(unknown) && isinteger(unknown) && 1 <= unknown <= n
            throw(ArgumentError("unknown code $unknown is also a level ID"))
        end
        return LevelIndex(Base.OneTo(n),nothing,unknown)
    end
    ids isa AbstractVector && length(ids)==n || throw(DimensionMismatch("expected $n level IDs"))
    labels = collect(ids)
    rows = Dict{eltype(labels),Int}()
    sizehint!(rows,n)
    for (i,id) in enumerate(labels)
        valid_id(id) || throw(ArgumentError("invalid level ID at row $i"))
        absent_id(id,unknown) && throw(ArgumentError("ID $id at row $i equals the unknown code"))
        prev = get!(rows,idkey(id),i)
        prev == i || throw(ArgumentError("duplicate ID $id at rows $prev and $i"))
    end
    LevelIndex(labels,rows,unknown)
end

function row_for(idx,id,context,i,allow_absent)
    if absent_id(id,idx.unknown)
        allow_absent && return 0
        throw(ArgumentError("missing $context ID at index $i"))
    end
    valid_id(id) || throw(ArgumentError("invalid $context ID at index $i"))
    if isnothing(idx.rows)
        if isinteger(id) && 1 <= id <= length(idx.labels)
            return Int(id)
        end
    else
        row = get(idx.rows,idkey(id),0)
        row != 0 && return row
    end
    throw(ArgumentError("unrecognized $context ID $id at index $i"))
end

function map_rows(idx,ids,context; allow_absent=true)
    Base.require_one_based_indexing(ids)
    rows = Array{Int}(undef,size(ids))
    @inbounds for i in eachindex(rows,ids)
        rows[i] = row_for(idx,ids[i],context,i,allow_absent)
    end
    rows
end

function observation_rows(idx,ids)
    if isnothing(idx.rows) && isequal(idx.unknown,0) && eltype(ids) <: Integer
        n = length(idx.labels)
        all(i -> 0 <= i <= n,ids) || throw(ArgumentError("level out of range"))
        return ids
    end
    map_rows(idx,ids,"observation")
end
