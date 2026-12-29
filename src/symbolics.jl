
"""
    substitute_parameters(code, params)

Rewrite the anonymous function `code` built by `Symbolics.build_function` so that it takes a
single `params` argument in place of one argument per entry of `params`.

Callers pass `params...` as the last `length(params)` arguments to `build_function`, so the
parameter arguments are taken from the last `length(params)` slots of the generated signature
regardless of how `Symbolics` names them (for example `Gₚ`, `mₚ` or `__argₛᵧₘ…`). Those arguments
are removed from the signature, replaced in the body by `params.k` for each key `k` of `params`,
and a single trailing `params` argument is appended. When `params` is empty, only `params` is
appended.

This walks the expression rather than round-tripping it through `string` and `Meta.parse`. The
generated code reaches ~1 MB for a matrix-valued quantity in 18 degrees of freedom, where the
text round-trip is both slow and dependent on how `Base.show` happens to render an `Expr`.
"""
function substitute_parameters(code, params)
    Meta.isexpr(code, :function, 2) && Meta.isexpr(code.args[1], :tuple) ||
        error("substitute_parameters expects `function (args...) ... end`, got $(repr(code))")

    all_args = (code.args[1]::Expr).args
    nparams = length(params)
    length(all_args) >= nparams ||
        throw(ArgumentError(
            "substitute_parameters expected at least $(nparams) argument(s) in the generated " *
            "function, got $(length(all_args))"))

    param_args = @view all_args[(end - nparams + 1):end]
    all(a -> a isa Symbol, param_args) ||
        throw(ArgumentError(
            "substitute_parameters expected plain symbol parameter arguments, got $(repr(collect(param_args)))"))

    signature = Expr(:tuple)
    sizehint!(signature.args, length(all_args) - nparams + 1)
    append!(signature.args, @view all_args[1:(end - nparams)])
    push!(signature.args, :params)

    isempty(param_args) && return Expr(:function, signature, code.args[2])

    substitutions = Dict{Symbol, Expr}()
    sizehint!(substitutions, nparams)
    for (arg, k) in zip(param_args, keys(params))
        substitutions[arg::Symbol] = :(params.$k)
    end

    return Expr(:function, signature, substitute_symbols(code.args[2], substitutions))
end

substitute_symbols(ex::Symbol, substitutions) = get(substitutions, ex, ex)

function substitute_symbols(ex::Expr, substitutions)
    Expr(ex.head, Any[substitute_symbols(a, substitutions) for a in ex.args]...)
end

# Literals, `LineNumberNode`s and `QuoteNode`s pass through unchanged.
substitute_symbols(ex, substitutions) = ex

function symbolize(p::Union{AbstractArray, Tuple}, name)
    vars = @variables $(name)[axes(p)...]
    first(vars)
end

function symbolize(x::T, name) where {T <: Number}
    vars = @variables $(name)::Real
    first(vars)
end

function symbolize(
        p::Union{SymbolicUtils.BasicSymbolicImpl.Type,
            AbstractArray{<:SymbolicUtils.BasicSymbolicImpl.Type}, Symbolics.Arr{<:Num}},
        name)
    p
end

function symbolize(params::NamedTuple)
    NamedTuple{keys(params)}(Tuple(symbolize(v, Symbol("$(k)ₚ"))
    for (k, v) in pairs(params)))
end

function symbolize(::Union{Nothing, NullParameters})
    NamedTuple{}()
end

function generate_code(code)
    @RuntimeGeneratedFunction(code)
end

function generate_code(code::NamedTuple)
    NamedTuple{keys(code)}(Tuple(generate_code(c) for c in code))
end
