using EulerLagrange
using EulerLagrange: NullParameters, substitute_parameters, generate_code
using Symbolics
using Test

params = (a = 1, b = [2, 2], c = (3, 3))
sparams = symbolize(params)

@test isequal(sparams, symbolize(sparams))

@variables aₚ bₚ[1:2] cₚ[1:2]

@test isequal(aₚ, symbolize(aₚ, :aₚ))
@test isequal(bₚ, symbolize(bₚ, :bₚ))
@test isequal(cₚ, symbolize(cₚ, :cₚ))

@test isequal(sparams.a, aₚ)
@test isequal(sparams.b, bₚ)
@test isequal(sparams.c, cₚ)

@test symbolize(nothing) == NamedTuple()
@test symbolize(NullParameters()) == NamedTuple()

@testset "substitute_parameters matches trailing parameter slots by position" begin
    # Classic `build_function` naming (`kₚ`)
    classic = :(function (t, Q, P, mₚ, kₚ)
        P[1]^2 / (2 * mₚ) + kₚ * Q[1]^2 / 2
    end)
    rw_classic = substitute_parameters(classic, (m = 1, k = 2))
    @test rw_classic.args[1] == :((t, Q, P, params))
    f_classic = generate_code(rw_classic)
    @test f_classic(0.0, [2.0], [3.0], (m = 4.0, k = 5.0)) == 9.0 / 8.0 + 10.0

    # `fast_toexpr` hashed argument naming (`__argₛᵧₘ…`)
    hashed = :(function (__argₛᵧₘ1, __argₛᵧₘ2, __argₛᵧₘ3, __argₛᵧₘ4, __argₛᵧₘ5, __argₛᵧₘ6)
        local c0 = __argₛᵧₘ1
        local c1 = __argₛᵧₘ4
        local c2 = __argₛᵧₘ5
        local c3 = __argₛᵧₘ6
        c0[1] = c1[1] / c2[1]
        c0[2] = c1[2] / c2[2] + c3
        c0
    end)
    rw_hashed = substitute_parameters(hashed, (m = [1, 2], k = 3))
    @test rw_hashed.args[1] == :((__argₛᵧₘ1, __argₛᵧₘ2, __argₛᵧₘ3, __argₛᵧₘ4, params))
    f_hashed = generate_code(rw_hashed)
    out = zeros(2)
    f_hashed(out, 0.0, [0.0, 0.0], [6.0, 10.0], (m = [2.0, 5.0], k = 7.0))
    @test out == [3.0, 9.0]

    # Empty parameter tuple appends `:params` without touching existing arguments
    no_params = :(function (__argₛᵧₘ1, __argₛᵧₘ2)
        __argₛᵧₘ1 + __argₛᵧₘ2
    end)
    rw_empty = substitute_parameters(no_params, NamedTuple())
    @test rw_empty.args[1] == :((__argₛᵧₘ1, __argₛᵧₘ2, params))
    @test generate_code(rw_empty)(2.0, 3.0, NamedTuple()) == 5.0

    # Boundary case: zero non-parameter arguments (`length(all_args) == nparams`)
    only_params = :(function (mₚ, kₚ)
        mₚ + kₚ
    end)
    rw_only = substitute_parameters(only_params, (m = 1, k = 2))
    @test rw_only.args[1] == :((params,))
    @test generate_code(rw_only)((m = 3.0, k = 4.0)) == 7.0

    # Invalid inputs fail loudly
    @test_throws r"^substitute_parameters expects" substitute_parameters(
        :(x + 1), (a = 1,))
    @test_throws r"^ArgumentError: substitute_parameters expected at least 2" substitute_parameters(
        :(function (a,)
            a
        end),
        (m = 1, k = 2))
    @test_throws r"^ArgumentError: substitute_parameters expected plain symbol" substitute_parameters(
        :(function (a, b::Float64)
            a + b
        end),
        (k = 1,))
end

# Exercise `SymbolicUtils.Code.fast_toexpr` directly so parameterized systems are verified against
# hashed argument names regardless of which codegen path `Symbolics.build_function` selects.
const _SU = Symbolics.SymbolicUtils
if isdefined(_SU.Code, :fast_toexpr) && isdefined(_SU, :IRStructure) &&
   isdefined(_SU, :populate_ir!) && isdefined(Symbolics, :VartypeT)
    @testset "substitute_parameters with fast_toexpr output" begin
        function build_fast(eq, args...)
            ir = _SU.IRStructure{Symbolics.VartypeT}()
            for item in (eq isa AbstractArray ? eq : (eq,))
                _SU.populate_ir!(ir, Symbolics.unwrap(item))
            end
            conv = (ex, st) -> _SU.Code.fast_toexpr(ex, ir, copy(st.rewrites))
            Symbolics.build_function(
                eq, args...; expression = Val{true}, cse = false, conv = conv)
        end

        t, q, p = hamiltonian_variables(2)
        pvals = (m₁ = 2.0, m₂ = 3.0, k₁ = 5.0, k₂ = 7.0, k = 11.0)
        sp = symbolize(pvals)
        H = p[1]^2 / (2 * sp.m₁) + p[2]^2 / (2 * sp.m₂) +
            sp.k₁ * q[1]^2 / 2 + sp.k₂ * q[2]^2 / 2 + sp.k * (q[1] - q[2])^2 / 2

        @variables Q[1:2] P[1:2]
        Hs = Symbolics.scalarize(H)
        v = [expand_derivatives(Differential(p[i])(Hs)) for i in 1:2]
        f = [expand_derivatives(-Differential(q[i])(Hs)) for i in 1:2]
        Hs_s = EulerLagrange.substitute_hamiltonian_variables(Hs, q, p)
        v_s = EulerLagrange.substitute_hamiltonian_variables(v, q, p)
        f_s = EulerLagrange.substitute_hamiltonian_variables(f, q, p)

        H_code = substitute_parameters(build_fast(Hs_s, t, Q, P, sp...), sp)
        v_code = substitute_parameters(build_fast(v_s, t, Q, P, sp...)[2], sp)
        f_code = substitute_parameters(build_fast(f_s, t, Q, P, sp...)[2], sp)

        @test length(H_code.args[1].args) == 4 && last(H_code.args[1].args) === :params
        @test length(v_code.args[1].args) == 5 && last(v_code.args[1].args) === :params
        @test length(f_code.args[1].args) == 5 && last(f_code.args[1].args) === :params

        H_fn = generate_code(H_code)
        v_fn = generate_code(v_code)
        f_fn = generate_code(f_code)

        q₀ = [1.5, -0.5]
        p₀ = [4.0, -6.0]
        @test H_fn(0.0, q₀, p₀, pvals) ≈
              p₀[1]^2 / (2 * pvals.m₁) + p₀[2]^2 / (2 * pvals.m₂) +
              pvals.k₁ * q₀[1]^2 / 2 + pvals.k₂ * q₀[2]^2 / 2 +
              pvals.k * (q₀[1] - q₀[2])^2 / 2

        v_out = zeros(2)
        f_out = zeros(2)
        v_fn(v_out, 0.0, q₀, p₀, pvals)
        f_fn(f_out, 0.0, q₀, p₀, pvals)
        @test v_out ≈ [p₀[1] / pvals.m₁, p₀[2] / pvals.m₂]
        @test f_out ≈ [-(pvals.k₁ * q₀[1] + pvals.k * (q₀[1] - q₀[2])),
            -(pvals.k₂ * q₀[2] - pvals.k * (q₀[1] - q₀[2]))]
    end
end
