using ExplicitImports
using EulerLagrange
using Test

const NON_PUBLIC_QUALIFIED = (
    :Type,  # SymbolicUtils.BasicSymbolicImpl
)

test_explicit_imports(EulerLagrange;
    no_implicit_imports = false,  # package still uses implicit `using`
    all_qualified_accesses_are_public = (; ignore = NON_PUBLIC_QUALIFIED))
