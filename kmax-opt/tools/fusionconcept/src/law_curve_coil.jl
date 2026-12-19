"""A closed oriented current path in 3D. Columns are ordered vertices in metres."""
struct CurveCoil
    vertices_m::Matrix{Float64}
    current_A::Float64
    radius_m::Float64

    function CurveCoil(vertices::AbstractMatrix; current_A::Real, radius_m::Real)
        size(vertices,1)==3 && size(vertices,2)>=3 || throw(DimensionMismatch("a closed coil needs at least three 3D vertices"))
        X=Matrix{Float64}(vertices)
        all(isfinite,X) && isfinite(current_A) && isfinite(radius_m) && radius_m>0 ||
            throw(ArgumentError("coil coordinates and current must be finite and the core radius positive"))
        X[:,1]==X[:,end] && (X=X[:,1:end-1])
        size(X,2)>=3 && all(i->X[:,i]!=X[:,mod1(i+1,size(X,2))],axes(X,2)) ||
            throw(ArgumentError("closed coil vertices must have nonzero adjacent separation"))
        new(X,Float64(current_A),Float64(radius_m))
    end
end

"""Sample a periodic parametrization or spline on one complete parameter interval."""
function CurveCoil(curve; current_A::Real, radius_m::Real, interval=(0.0,2π), segments::Int=96)
    a,b=interval
    isfinite(a) && isfinite(b) && a<b && segments>=3 || throw(ArgumentError("invalid curve sampling interval or segment count"))
    X=reduce(hcat,(Float64[point...] for point in curve.(range(a,b;length=segments+1))))
    extent=maximum(abs,X.-X[:,1])
    norm(X[:,1]-X[:,end])<=1e-10*extent || throw(ArgumentError("current path parametrization must close on the supplied interval"))
    CurveCoil(X[:,1:end-1];current_A,radius_m)
end

"""Oriented endpoint columns for the existing mesh field and circuit interface."""
function coil_segments(coil::CurveCoil)
    X=coil.vertices_m
    segments=similar(X,3,2*size(X,2))
    segments[:,1:2:end].=X
    segments[:,2:2:end].=X[:,[2:size(X,2);1]]
    segments
end
