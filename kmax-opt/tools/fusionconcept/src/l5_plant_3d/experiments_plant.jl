"""Slender, prismatic 3D cantilever under a distributed end shear load.

The zero Poisson ratio removes the clamp's transverse Poisson constraint
from the beam comparison. Euler-Bernoulli and Timoshenko values are both
reported. Pointwise bending stress is compared away from the clamp and
loaded end, where Saint-Venant end effects invalidate the beam solution.
No analytical displacement or stress is imposed inside the finite element
solve. Mesh dimensions are controls, not calibration coefficients.
"""
function cantilever_benchmark(;nx=128,ny=2,nz=32)
    length_m=1.;width=height=0.1;force=1000.;young=2e11
    mesh=structured_hex_mesh(range(0,length_m;length=nx+1),
        range(-width/2,width/2;length=ny+1),range(-height/2,height/2;length=nz+1))
    material=ElasticMaterial(young,0.)
    system=assemble_elasticity(mesh,material)
    faces=[(e,1,1) for e in axes(mesh.cells,2) if mod(e,nx)==0]
    load=surface_load(mesh,faces;traction=(x,n,e)->[0.,0.,-force/(width*height)])
    bc=Dict(3i-3+k=>0. for i in axes(mesh.coordinates,2) if mesh.coordinates[1,i]==0 for k in 1:3)
    # Slender beams can exhaust the PCG refinement precision on the
    # reduced stiffness. Budget symbolic fill before factoring, as in the
    # thermomechanical wall solve. A denied allocation retains strict PCG.
    solution=solve_elasticity(system,bc;external_force=load.force,
        direct_factor_budget_bytes=512*1024^2,equilibrate_direct=true)
    stress=elastic_stress(mesh,material,solution)
    tip=findall(==(length_m),mesh.coordinates[1,:])
    deflection=-sum(solution.displacement_m[3 .* tip])/length(tip)
    inertia=width*height^3/12
    beam=force*length_m^3/(3young*inertia)
    timoshenko=beam+force*length_m/((5/6)*(young/2)*width*height)
    points=filter(q->0.2length_m<=q.point_m[1]<=0.8length_m,stress.points)
    exact=[force*(length_m-q.point_m[1])*q.point_m[3]/inertia for q in points]
    actual=[q.stress_Pa[1] for q in points]
    error=maximum(abs,actual-exact)/maximum(abs,exact)
    (;nx,ny,nz,elements=size(mesh.cells,2),dofs=length(solution.displacement_m),
        deflection_m=deflection,euler_bernoulli_m=beam,timoshenko_m=timoshenko,
        euler_bernoulli_relative_error=abs(deflection/beam-1),
        timoshenko_relative_error=abs(deflection/timoshenko-1),
        bending_stress_relative_error=error,
        equilibrium_residual=solution.relative_equilibrium_residual,
        stress_comparison_axial_fraction=[0.2,0.8])
end

"""Quarter annulus, internal pressure and plane-strain Lamé solution.

Both material and physical boundary conditions are supplied to the 3D
HEX8 solve. Cartesian stress is projected into the radial/hoop basis at
each Gauss point. Errors are normalized by the maximum absolute analytic
stress in that component, avoiding division by the zero outer radial stress.
"""
function lame_cylinder_benchmark(;nr=64,ntheta=32,nz=1,poisson=0.3)
    inner=1.;outer=2.;length_m=0.2;pressure=1e7;young=2e11
    mesh=structured_hex_mesh(range(inner,outer;length=nr+1),
        range(0,π/2;length=ntheta+1),range(0,length_m;length=nz+1);
        map=(r,θ,z)->(r*cos(θ),r*sin(θ),z))
    material=ElasticMaterial(young,poisson)
    system=assemble_elasticity(mesh,material)
    faces=[(e,1,-1) for e in axes(mesh.cells,2) if mod1(e,nr)==1]
    load=surface_load(mesh,faces;pressure=(x,e)->pressure)
    bc=Dict{Int,Float64}()
    for i in axes(mesh.coordinates,2)
        abs(mesh.coordinates[1,i])<1e-14 && (bc[3i-2]=0.)
        abs(mesh.coordinates[2,i])<1e-14 && (bc[3i-1]=0.)
        bc[3i]=0.
    end
    solution=solve_elasticity(system,bc;external_force=load.force)
    stress=elastic_stress(mesh,material,solution)
    A=pressure*inner^2/(outer^2-inner^2)
    B=pressure*inner^2*outer^2/(outer^2-inner^2)
    radial=Float64[];hoop=Float64[];radial_exact=Float64[];hoop_exact=Float64[]
    for q in stress.points
        r=hypot(q.point_m[1],q.point_m[2]);er=[q.point_m[1]/r,q.point_m[2]/r,0.]
        et=[-er[2],er[1],0.];tensor=stress_tensor(q.stress_Pa)
        push!(radial,dot(er,tensor*er));push!(hoop,dot(et,tensor*et))
        push!(radial_exact,A-B/r^2);push!(hoop_exact,A+B/r^2)
    end
    displacement_error=0.
    for i in axes(mesh.coordinates,2)
        r=hypot(mesh.coordinates[1,i],mesh.coordinates[2,i])
        exact=(1+poisson)/young*((1-2poisson)*A*r+B/r)
        actual=dot(mesh.coordinates[1:2,i]/r,solution.displacement_m[3i-2:3i-1])
        displacement_error=max(displacement_error,abs(actual/exact-1))
    end
    (;nr,ntheta,nz,poisson,elements=size(mesh.cells,2),dofs=length(solution.displacement_m),
        radial_stress_relative_error=maximum(abs,radial-radial_exact)/maximum(abs,radial_exact),
        hoop_stress_relative_error=maximum(abs,hoop-hoop_exact)/maximum(abs,hoop_exact),
        displacement_relative_error=displacement_error,
        equilibrium_residual=solution.relative_equilibrium_residual,
        minimum_scaled_jacobian=element_quality(mesh).minimum_scaled_jacobian)
end
