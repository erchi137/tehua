"""Cell-centred shells in a monotonically increasing coordinate (radius or flux).

The face area is in m², cell volume in m³, and the two one-sided metric
resistances at each face are in 1/m. A zero-area symmetry face is insulating.
"""
struct ShellGeometry
    edges::Vector{Float64}
    centers::Vector{Float64}
    volumes_m3::Vector{Float64}
    areas_m2::Vector{Float64}
    left_resistance_m_inv::Vector{Float64}
    right_resistance_m_inv::Vector{Float64}
end

# Eight-point Gauss-Legendre on [0,1], used for smooth metric integrals.
const SHELL_GAUSS_X = (0.0198550717512319, 0.101666761293187, 0.237233795041836,
    0.408282678752175, 0.591717321247825, 0.762766204958164, 0.898333238706813, 0.980144928248768)
const SHELL_GAUSS_W = (0.0506142681451881, 0.111190517226687, 0.156853322938944,
    0.181341891689181, 0.181341891689181, 0.156853322938944, 0.111190517226687, 0.0506142681451881)
_shell_integral(f, a, b) = (b-a) * sum(w*f(a+(b-a)*x) for (x,w) in zip(SHELL_GAUSS_X,SHELL_GAUSS_W))

"""Discretize a declared metric. `diffusion_metric` is ∫|∇ψ| dS.

Its default S²/V′ assumes a uniform |∇ψ| on each surface. Supply the surface
integral for general shaping. A supplied interval resistance integrates the
inverse diffusion metric between the given coordinates.
"""
function ShellGeometry(edges; volume_derivative, area,
                       diffusion_metric=x -> area(x)^2 / volume_derivative(x),
                       resistance=(a,b) -> _shell_integral(x -> inv(diffusion_metric(x)),a,b),
                       cell_volume=(a,b) -> _shell_integral(volume_derivative,a,b))
    x = Float64.(collect(edges))
    length(x) >= 2 && all(isfinite,x) && all(>(0),diff(x)) ||
        throw(ArgumentError("shell edges must be finite and strictly increasing"))
    c = x[1:end-1] .+ diff(x)./2
    all(x[i] < c[i] < x[i+1] for i in eachindex(c)) ||
        throw(ArgumentError("shell centers must be representable inside their cells"))
    areas = Float64.(area.(x))
    volumes = Float64[cell_volume(x[i],x[i+1]) for i in eachindex(c)]
    all(isfinite,areas) && all(>=(0),areas) && all(>(0),areas[2:end-1]) &&
        all(isfinite,volumes) && all(>(0),volumes) || throw(ArgumentError("invalid shell metric"))
    left = zeros(length(x)); right = zeros(length(x))
    for i in eachindex(c)
        right[i] = iszero(areas[i]) ? Inf : resistance(x[i],c[i])
        left[i+1] = iszero(areas[i+1]) ? Inf : resistance(c[i],x[i+1])
        right[i] > 0 && left[i+1] > 0 && (isfinite(right[i]) || iszero(areas[i])) &&
            (isfinite(left[i+1]) || iszero(areas[i+1])) || throw(ArgumentError("invalid shell resistance"))
    end
    ShellGeometry(x,c,volumes,areas,left,right)
end

function cylindrical_shell_geometry(edges; length_m::Real)
    isfinite(length_m) && length_m > 0 && all(>=(0),edges) ||
        throw(ArgumentError("a cylindrical metric needs nonnegative radii and positive finite length"))
    factor = 2π*length_m
    metric(r) = factor*r
    ShellGeometry(edges; volume_derivative=metric, area=metric,
        resistance=(a,b) -> log1p((b-a)/a)/factor)
end

"""Nested toroidal surfaces with R=R₀+r cos(θ+asin(δ)sinθ), Z=κr sinθ."""
function toroidal_shell_geometry(edges; major_radius_m::Real, elongation::Real=1.0,
                                triangularity::Real=0.0)
    isfinite(major_radius_m) && isfinite(elongation) && elongation > 0 &&
        abs(triangularity) < 1 && all(r -> 0 <= r < major_radius_m,edges) ||
        throw(ArgumentError("invalid nested toroidal metric"))
    factor = 4π^2*major_radius_m
    if elongation == 1 && iszero(triangularity)
        circular_metric(r) = factor*r
        return ShellGeometry(edges; volume_derivative=circular_metric, area=circular_metric,
            resistance=(a,b) -> log1p((b-a)/a)/factor)
    end
    α = asin(triangularity)
    moments = map(0:127) do i
        θ = 2π*i/128
        angle = θ+α*sin(θ)
        Rr = cos(angle); Zr = elongation*sin(θ)
        Rt = -sin(angle)*(1+α*cos(θ)); Zt = elongation*cos(θ)
        jac = Rr*Zt-Zr*Rt
        jac > 0 || throw(ArgumentError("toroidal poloidal map must be regular"))
        (Rr,jac,hypot(Rt,Zt),(Rt^2+Zt^2)/jac)
    end
    coefficients(k) = (factor*sum(m[k] for m in moments)/length(moments),
        4π^2*sum(m[1]*m[k] for m in moments)/length(moments))
    moments_by_metric = map(coefficients,2:4)
    metric(k,r) = r*sum(moments_by_metric[k].*(1,r))
    A,B = moments_by_metric[3]
    resistance(a,b) = (log1p((b-a)/a)-log1p(B*(b-a)/(A+B*a)))/A
    ShellGeometry(edges; volume_derivative=r->metric(1,r), area=r->metric(2,r),
        diffusion_metric=r->metric(3,r), resistance)
end

"""One face flux per orientation, increasing coordinate at both ends."""
_shell_internal_conductance(k,left,right) =
    inv.(left[2:end-1]./k[2:end] .+ right[2:end-1]./k[1:end-1])

function shell_diffusive_conductance(geometry::ShellGeometry, conductivity)
    n = length(geometry.centers)
    k = conductivity isa Real ? fill(Float64(conductivity),n) : Float64.(collect(conductivity))
    length(k) == n || throw(DimensionMismatch("one conductivity per shell is required"))
    all(isfinite,k) && all(>=(0),k) || throw(ArgumentError("invalid shell conductivity"))
    left,right=geometry.left_resistance_m_inv,geometry.right_resistance_m_inv
    [inv(right[1]/k[1]); _shell_internal_conductance(k,left,right); inv(left[end]/k[end])]
end

function shell_conductive_flux(values, conductance, left::Real, right::Real)
    length(conductance) == length(values)+1 || throw(DimensionMismatch("one conductance per face is required"))
    all(isfinite,values) && all(isfinite,conductance) && all(>=(0),conductance) &&
        all(isfinite,(left,right)) || throw(ArgumentError("invalid shell conduction inputs"))
    -conductance .* diff([left; values; right])
end

function shell_divergence(geometry::ShellGeometry, integrated_flux)
    length(integrated_flux) == length(geometry.edges) || throw(DimensionMismatch("one integrated flux per face is required"))
    all(isfinite,integrated_flux) || throw(ArgumentError("shell flux must be finite"))
    all(f->!iszero(geometry.areas_m2[f]) || iszero(integrated_flux[f]),eachindex(integrated_flux)) ||
        throw(ArgumentError("a collapsed symmetry face must have zero flux"))
    diff(integrated_flux) ./ geometry.volumes_m3
end
