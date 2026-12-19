"""Elastic free-gas kernel with evaluated zero-Kelvin cross section and CM angles.

Target velocities are collision-rate weighted. The second rejection uses
the actual zero-Kelvin elastic cross section, rather than assuming a smooth
constant cross section in a resonance. This describes free atoms; it is not
a bound-atom S(alpha,beta) scattering law for a solid or molecular liquid.
The numerical target-speed truncation and endpoint continuation are exposed.
"""
struct FreeGasElasticKernel
    mass_ratio::Float64
    zero_K_cross_section::ENDFTabulation
    angle::Union{Nothing,NuclearAngularLaw}
    maximum_cross_section_b::Float64
end

function FreeGasElasticKernel(mass_ratio,table::ENDFTabulation,angle=nothing)
    isfinite(mass_ratio)&&mass_ratio>0 && all(==(2),table.interpolation) &&
        all(>=(0),table.y) && maximum(table.y)>0 || throw(ArgumentError("invalid free-gas elastic data"))
    FreeGasElasticKernel(Float64(mass_ratio),table,angle,maximum(table.y))
end

function FreeGasElasticKernel(data::ProcessedNuclearData)
    table=processed_cross_section(data,2;temperature="0K")
    product=processed_product(data,2,0)
    product.particle==:neutron && product.center_of_mass && length(product.laws)==1 &&
        only(product.laws) isa UncorrelatedEmission || throw(ArgumentError("elastic CM angular law required"))
    FreeGasElasticKernel(product.target_mass,table,only(product.laws).angle)
end

free_gas_xs(kernel::FreeGasElasticKernel,E)=
    kernel.zero_K_cross_section(clamp(E,first(kernel.zero_K_cross_section.x),last(kernel.zero_K_cross_section.x)))

function probability_mean(p::NuclearProbability)
    value=0.;previous=0.
    for i in 1:p.discrete_lines
        value+=(p.cumulative[i]-previous)*p.x[i];previous=p.cumulative[i]
    end
    for i in p.discrete_lines+1:length(p.x)-1
        probability=p.cumulative[i+1]-p.cumulative[i]
        probability==0 && continue
        a,b=p.density[i:i+1]
        z=p.interpolation==1 ? .5 : (a+2b)/(3(a+b))
        value+=probability*muladd(z,p.x[i+1]-p.x[i],p.x[i])
    end
    value
end

function stationary_elastic_mean_heat(kernel::FreeGasElasticKernel,E)
    mu=if kernel.angle===nothing
        0.
    else
        i,f=incident_bracket(kernel.angle.energies,E)
        (1-f)*probability_mean(kernel.angle.measures[i])+f*probability_mean(kernel.angle.measures[i+1])
    end
    2kernel.mass_ratio/(kernel.mass_ratio+1)^2*E*(1-mu)
end

function free_gas_cross_section_bounds(kernel,Elo,Ehi)
    0<=Elo<Ehi || throw(ArgumentError("invalid relative-energy interval"))
    table=kernel.zero_K_cross_section
    lower,upper=minmax(free_gas_xs(kernel,Elo),free_gas_xs(kernel,Ehi))
    for i in searchsortedfirst(table.x,Elo):searchsortedlast(table.x,Ehi)
        lower=min(lower,table.y[i]);upper=max(upper,table.y[i])
    end
    lower,upper
end

"""Collision-weighted Maxwell target proposal for a constant cross section.

The radial envelope is a mixture of x^2 exp(-x^2) and x^3 exp(-x^2).
The relative-speed rejection restores the flux factor. All velocities use
sqrt(eV) units, so the neutron's energy is its velocity's squared norm.
"""
function free_gas_target_proposal(mass_ratio,E,direction,kT_eV,rng;speed_limit=Inf)
    beta=sqrt(kT_eV/mass_ratio);v=sqrt(E);reduced=v/beta
    maxwell_fraction=reduced*sqrt(pi)/(reduced*sqrt(pi)+2)
    attempts=0
    while true
        attempts+=1
        x=rand(rng)<maxwell_fraction ? sqrt(sum(abs2(randn(rng)) for _ in 1:3)/2) :
            sqrt(-log(1-rand(rng))-log(1-rand(rng)))
        x>speed_limit && continue
        mu=2rand(rng)-1
        relative=sqrt((reduced-x)^2+2reduced*x*(1-mu))
        rand(rng)*(reduced+x)<=relative || continue
        target=mul3(scatter_direction(direction,mu,2pi*rand(rng)),beta*x)
        return (;target,attempts)
    end
end

function sample_free_gas_elastic(kernel::FreeGasElasticKernel,E,direction,temperature_K,rng;
    target_speed_limit=10.)
    all(x->isfinite(x)&&x>0,(E,temperature_K,target_speed_limit)) &&
        target_speed_limit>=6 && isapprox(norm3(direction),1.;rtol=1e-12) ||
        throw(ArgumentError("positive energy/temperature and a unit incident direction required"))
    A=kernel.mass_ratio;kT=temperature_K*1.380649e-23/1.602176634e-19
    beta=sqrt(kT/A);v=sqrt(E);L=Float64(target_speed_limit)
    low=max(0.,v-L*beta)^2;high=(v+L*beta)^2
    xsmin,xsmax=free_gas_cross_section_bounds(kernel,low,high)
    xsmax>0 || throw(DomainError((low,high),"no elastic support in the thermal relative-energy interval"))
    # Bounds use endpoint continuation of the supplied finite zero-K table.
    # Maxwell radial tail and its first moment have elementary upper bounds.
    p_tail=(2L+1/L)*exp(-L^2)/sqrt(pi)
    first_tail=2*(L^2+1)*exp(-L^2)/sqrt(pi)
    tail_bound=xsmin>0 ? min(1.,kernel.maximum_cross_section_b/xsmin*
        (p_tail+beta/v*first_tail)/(1-p_tail)) : 1.
    neutron=mul3(point3(direction),v);proposals=0;attempts=0
    target=(0.,0.,0.);relative=(0.,0.,0.);relative_E=0.
    while true
        proposal=free_gas_target_proposal(A,E,direction,kT,rng;speed_limit=L)
        proposals+=1;attempts+=proposal.attempts
        target=proposal.target;relative=sub3(neutron,target);relative_E=dot3(relative,relative)
        value=free_gas_xs(kernel,relative_E)
        value<=xsmax*(1+16eps()) || error("free-gas rejection envelope was violated")
        rand(rng)*xsmax<=value && break
    end
    mu=kernel.angle===nothing ? 2rand(rng)-1 : sample_angle(kernel.angle,relative_E,rng)
    outgoing_relative=scatter_direction(unit3(relative),mu,2pi*rand(rng))
    centre=mul3(add3(neutron,mul3(target,A)),1/(A+1))
    outgoing=add3(centre,mul3(outgoing_relative,A/(A+1)*sqrt(relative_E)))
    momentum=add3(neutron,mul3(target,A))
    target_out=mul3(sub3(momentum,outgoing),1/A)
    outgoing_E=dot3(outgoing,outgoing);target_before=A*dot3(target,target);target_after=A*dot3(target_out,target_out)
    defect=E+target_before-outgoing_E-target_after
    momentum_defect=norm3(sub3(momentum,add3(outgoing,mul3(target_out,A))))
    (;energy_eV=outgoing_E,direction=unit3(outgoing),target_initial_velocity=target,target_final_velocity=target_out,
        target_initial_energy_eV=target_before,target_final_energy_eV=target_after,
        material_energy_transfer_eV=target_after-target_before,
        relative_energy_defect=abs(defect)/max(E+target_before,outgoing_E+target_after),
        relative_momentum_defect=momentum_defect/max(norm3(neutron)+A*norm3(target),eps()),
        target_speed_tail_probability_bound=tail_bound,target_speed_limit=L,
        endpoint_continuation_used=relative_E<first(kernel.zero_K_cross_section.x)||relative_E>last(kernel.zero_K_cross_section.x),
        relative_incident_energy_eV=relative_E,CM_cosine=mu,proposals,attempts,
        scattering_model="free-gas with Doppler-broadening rejection correction")
end
