# Julia 1.10's BigFloat arithmetic allocates at a process-global precision.
# These operations explicitly allocate an MPFR result at the fuel model's
# precision and supply the rounding mode on every call.
const FUEL_PRECISION_BITS = 192
const FUEL_MPFR = Base.MPFR.libmpfr

struct FuelFloat <: AbstractFloat
    value::BigFloat
    FuelFloat(x::Real)=new(BigFloat(x,RoundNearest;precision=FUEL_PRECISION_BITS))
    FuelFloat(x::FuelFloat)=x
    FuelFloat(x::BigFloat,::Val{:owned})=new(x)
end

fuel_float_output()=BigFloat(;precision=FUEL_PRECISION_BITS)
Base.convert(::Type{FuelFloat},x::Real)=FuelFloat(x)
Base.convert(::Type{BigFloat},x::FuelFloat)=x.value
Base.promote_rule(::Type{FuelFloat},::Type{T}) where {T<:Union{Integer,Float16,Float32,Float64}} = FuelFloat
Base.Float64(x::FuelFloat)=Float64(x.value,RoundNearest)
Base.isfinite(x::FuelFloat)=isfinite(x.value)
Base.isnan(x::FuelFloat)=isnan(x.value)
Base.signbit(x::FuelFloat)=signbit(x.value)
Base.iszero(x::FuelFloat)=iszero(x.value)
Base.isless(a::FuelFloat,b::FuelFloat)=isless(a.value,b.value)
Base.:(==)(a::FuelFloat,b::FuelFloat)=a.value==b.value
Base.:<(a::FuelFloat,b::FuelFloat)=a.value<b.value
Base.:<=(a::FuelFloat,b::FuelFloat)=a.value<=b.value
Base.zero(::Type{FuelFloat})=FuelFloat(0)
Base.one(::Type{FuelFloat})=FuelFloat(1)
Base.eps(::Type{FuelFloat})=FuelFloat(0x1p-191)
Base.floatmin(::Type{FuelFloat})=FuelFloat(floatmin(Float64))
Base.abs(a::FuelFloat)=signbit(a) ? -a : a
Base.:-(a::FuelFloat)=zero(FuelFloat)-a
Base.muladd(a::FuelFloat,b::FuelFloat,c::FuelFloat)=a*b+c

function Base.:+(a::FuelFloat,b::FuelFloat)
    r=fuel_float_output()
    ccall((:mpfr_add,FUEL_MPFR),Cint,(Ref{BigFloat},Ref{BigFloat},Ref{BigFloat},Cint),r,a.value,b.value,0)
    FuelFloat(r,Val(:owned))
end
function Base.:-(a::FuelFloat,b::FuelFloat)
    r=fuel_float_output()
    ccall((:mpfr_sub,FUEL_MPFR),Cint,(Ref{BigFloat},Ref{BigFloat},Ref{BigFloat},Cint),r,a.value,b.value,0)
    FuelFloat(r,Val(:owned))
end
function Base.:*(a::FuelFloat,b::FuelFloat)
    r=fuel_float_output()
    ccall((:mpfr_mul,FUEL_MPFR),Cint,(Ref{BigFloat},Ref{BigFloat},Ref{BigFloat},Cint),r,a.value,b.value,0)
    FuelFloat(r,Val(:owned))
end
function Base.:/(a::FuelFloat,b::FuelFloat)
    r=fuel_float_output()
    ccall((:mpfr_div,FUEL_MPFR),Cint,(Ref{BigFloat},Ref{BigFloat},Ref{BigFloat},Cint),r,a.value,b.value,0)
    FuelFloat(r,Val(:owned))
end
function Base.log(a::FuelFloat)
    r=fuel_float_output()
    ccall((:mpfr_log,FUEL_MPFR),Cint,(Ref{BigFloat},Ref{BigFloat},Cint),r,a.value,0)
    FuelFloat(r,Val(:owned))
end
function Base.exp(a::FuelFloat)
    r=fuel_float_output()
    ccall((:mpfr_exp,FUEL_MPFR),Cint,(Ref{BigFloat},Ref{BigFloat},Cint),r,a.value,0)
    FuelFloat(r,Val(:owned))
end
function Base.expm1(a::FuelFloat)
    r=fuel_float_output()
    ccall((:mpfr_expm1,FUEL_MPFR),Cint,(Ref{BigFloat},Ref{BigFloat},Cint),r,a.value,0)
    FuelFloat(r,Val(:owned))
end
function fuel_ldexp(a::FuelFloat,power)
    r=fuel_float_output()
    ccall((:mpfr_mul_2si,FUEL_MPFR),Cint,(Ref{BigFloat},Ref{BigFloat},Clong,Cint),r,a.value,power,0)
    FuelFloat(r,Val(:owned))
end
