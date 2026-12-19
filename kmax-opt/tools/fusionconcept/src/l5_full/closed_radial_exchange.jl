"""Conservative nodal representation of one nonnegative, directional energy measure."""
function directional_radial_nodes(edges,n,q,m2)
    es=GK.flux_energy_grid(edges)
    size(n)==size(q)==size(m2) && size(n,1)==length(es) ||
        throw(ArgumentError("incomplete directional radial spectrum"))
    all(x->all(v->isfinite(v)&&v>=0,x),(n,q,m2)) ||
        throw(DomainError(size(n),"nonfinite or negative directional radial measure"))
    rates=zeros(size(n));particle_bound=zeros(size(n,2));energy_bound=zeros(size(n,2))
    tol(x...)=128eps(Float64)*max(abs.(x)...,floatmin(Float64))
    for j in axes(n,2)
        for b in eachindex(es)
            number,work,square=n[b,j],q[b,j],m2[b,j]
            if iszero(number)
                iszero(work) && iszero(square) || throw(DomainError((;b,j),"empty particle bin carries kinetic energy"))
                continue
            end
            lo=es[b];mean=work/number
            # Compare the extensive moments before dividing. In subnormal
            # Maxwellian tails a single joule-rate rounding quantum becomes
            # a large relative error after division by the particle rate.
            minimum_work=lo*number
            work+tol(work,minimum_work)>=minimum_work && square+tol(square,mean*work)>=mean*work ||
                throw(DomainError((;b,j,number,work,square),"directional moments violate energy support or variance"))
            if b<length(es)
                hi=es[b+1]
                upper=(lo+hi)*work-lo*hi*number
                maximum_work=hi*number
                work<=maximum_work+tol(work,maximum_work) && square<=upper+tol(square,(lo+hi)*work,lo*hi*number) ||
                    throw(DomainError((;b,j,number,work,square),"directional moments exceed the finite energy interval"))
                hot=number*clamp((mean-lo)/(hi-lo),0.,1.)
                cold=number-hot
                rates[b,j]+=cold;rates[b+1,j]+=hot
                spread=number*max(0.,(mean-lo)*(hi-mean))/(hi-lo)
                particle_bound[j]+=2spread;energy_bound[j]+=(lo+hi)*spread
            else
                # Collapsing the infinite tail to the top node leaves an energy
                # deficit. Transfer particles from the nearest occupied lower
                # nodes, charging each transfer to the energy transport bound.
                excess=max(0.,work-lo*number)
                remaining=excess
                rates[end,j]+=number
                for i in length(es)-1:-1:1
                    iszero(remaining) && break
                    displacement=lo-es[i]
                    shift=min(rates[i,j],remaining/displacement)
                    transferred=shift*displacement
                    rates[i,j]-=shift
                    rates[end,j]+=shift
                    energy_bound[j]+=es[i]*transferred
                    remaining=max(0.,remaining-transferred)
                end
                remaining<=tol(work,lo*number,excess) ||
                    throw(DomainError((;b,j,number,work,unrepresented=remaining),"tail mean energy is outside the finite nodal support"))
                particle_bound[j]+=2excess
                energy_bound[j]+=max(0.,square-lo*work)
            end
        end
        isapprox(sum(view(rates,:,j)),sum(view(n,:,j));rtol=1e-12) &&
            isapprox(dot(es,view(rates,:,j)),sum(view(q,:,j));rtol=1e-12) ||
            throw(DomainError(j,"nodal projection did not conserve particle and energy moments"))
    end
    (;rates,particle_bound,energy_bound)
end

# Extremal energy of a fixed number of returns from an effusive Maxwellian
# is attained by taking the coldest or hottest accessible particles first.
function maxwell_return_feasible(lo,hi,T,unit,n,q)
    isfinite(lo) && lo>=0 && hi>lo && isfinite(T) && T>0 &&
        all(x->isfinite(x)&&x>=0,(unit,n,q)) || throw(ArgumentError("invalid effusive energy bin or return demand"))
    a,b=lo/T,hi/T
    number(x,y)=GK.gamma_bin_mass(2,x,y;weight=unit)
    energy(x,y)=GK.gamma_bin_mass(3,x,y;weight=2T*unit)
    cap=number(a,b);power=energy(a,b)
    tolerance(x,y)=128eps(Float64)*max(x,y,floatmin(Float64))
    if iszero(n) || iszero(cap) || n>cap+tolerance(n,cap) || q>power+tolerance(q,power)
        return (;qualified=iszero(n)&&iszero(q),available_particles=cap,available_energy=power)
    end
    function extremal_energy(hot)
        left=a;right=isfinite(b) ? b : max(a+1.,2a)
        if isinf(b)
            while hot ? number(right,b)>n : number(a,right)<min(n,cap)
                right=2right+1.
            end
        end
        while true
            mid=left+(right-left)/2
            (mid==left || mid==right) && break
            if hot ? number(mid,b)>n : number(a,mid)<n
                left=mid
            else
                right=mid
            end
        end
        x,y=hot ? (left,b) : (a,right)
        count=number(x,y)
        # At a very small demand, the cutoff may be one ulp from a finite
        # endpoint. Integrating that entire slice would use more than n particles.
        # Its conditional mean remains resolvable even in this limit.
        slice_min=T*x;slice_max=T*y
        mean=count>0 ? clamp(energy(x,y)/count,slice_min,slice_max) : (hot ? slice_min : slice_max)
        n*mean
    end
    if n>=cap
        lower=upper=n*(power/cap)
    else
        lower=extremal_energy(false);upper=extremal_energy(true)
    end
    qualified=lower-tolerance(lower,q)<=q<=upper+tolerance(upper,q)
    (;qualified,available_particles=cap,available_energy=power,minimum_energy=lower,maximum_energy=upper)
end

# A hot upstream SOL may extend beyond the finite burn grid. Continue
# the same uniform speed spacing for the donor integral only. At the
# upper node exp(-E/kT) <= eps()^2, including ample room for E^(3/2).
# No population in the extension is available to the returning stream.
function sol_donor_support(edges,kT)
    last_edge=last(edges)
    isfinite(kT) && kT>0 && first(edges)==0 && isfinite(last_edge) && last_edge>0 ||
        throw(DomainError(kT,"invalid SOL donor support"))
    n=length(edges)-1
    stop=ceil(Int,n*sqrt(-2log(eps(Float64))*kT/last_edge))
    stop>n || throw(DomainError(kT,"unresolved SOL donor grid"))
    # A separate finite tail consumes neither core bins nor fusion rates.
    [edges;[last_edge*(i/n)^2 for i in n+1:stop]]
end

function closed_return_supply_replayed(supply,remaining,incoming,edges,masses,area,window;atom_unit=1.,explain=false)
    rejected(reason)=explain ? throw(ArgumentError("finite upstream SOL supply: "*reason)) : false
    isfinite(atom_unit) && atom_unit>0 || return false
    supply["qualified"] && isempty(supply["violations"]) && isempty(get(supply,"grid_gaps",[])) || return false
    density=supply["density_m3"];volume=supply["first_cell_volume_m3"];d=supply["deuterium_fraction"]
    temp=supply["temperature_eV"]
    all(x->isfinite(x)&&x>0,(density,volume,area,temp["ion"],temp["electron"],window["end_s"],window["step_s"])) &&
        0<=d<=1 && length(supply["available_shell_atoms"])==length(remaining)==length(masses)==3 || return false
    turnover=get(supply,"renewals_per_s",zeros(3))
    if haskey(supply,"renewals_per_s")
        length(turnover)==3 && all(x->isfinite(x)&&x>=0,turnover) || return false
        for (j,f,T) in zip(1:3,(d,1-d,1.),(temp["ion"],temp["ion"],temp["electron"]))
            throughput=turnover[j]*density*f*volume
            available_rate=min(f*supply["axial_throughput_s"],supply["passing_s"][j],
                supply["passing_W"][j]/(1.5T*Edge.e_C))
            isfinite(available_rate) && throughput<=(1+1e-12)*max(0.,available_rate) || return false
        end
    end
    steps=ceil(Int,window["end_s"]/window["step_s"])
    for (j,f,T) in zip(1:3,(d,1-d,1.),(temp["ion"],temp["ion"],temp["electron"]))
        available=supply["available_shell_atoms"][j]
        initial=get(supply,"instantaneous_shell_atoms",supply["available_shell_atoms"])[j]
        final=remaining[j]
        length(available)==length(initial)==length(final)==length(edges) && all(x->isfinite(x)&&x>=0,initial) && all(x->isfinite(x)&&x>=0,final) || return false
        kT=T*Edge.e_C
        number=density*f*volume
        tail=get(supply,"excluded_tail",nothing)
        extra_n=tail===nothing ? 0. : tail["atoms"][j]
        extra_q=tail===nothing ? 0. : tail["energy_J"][j]
        all(x->isfinite(x)&&x>=0,(extra_n,extra_q)) || return false
        isapprox(sum(initial)+extra_n,number;rtol=1e-12) &&
            isapprox(dot(edges,initial)+extra_q,1.5kT*number;rtol=1e-12) || return false
        normalized=zeros(length(edges))
        if number>0
            full=extra_n>0 ? sol_donor_support(edges,kT) : edges
            speed=sqrt.(2 .* full ./ masses[j])
            half_cell=speed[2]/2
            phase_volume=(speed.+half_cell).^3 .- max.(0.,speed.-half_cell).^3
            mean=1.5kT
            first(full)<mean<dot(full,phase_volume)/sum(phase_volume) || return false
            # Production stores normalized populations before converting to
            # atoms. Subnormal tails do not commute with this conversion.
            population=thermal_shell_population(full,phase_volume,number/atom_unit,mean)
            normalized=view(population,eachindex(edges))
            expected=population.*atom_unit
            all(isapprox.(initial,view(expected,eachindex(edges));rtol=1e-10,atol=0.)) ||
                return rejected("species $j instantaneous Maxwellian does not replay")
            outside=length(edges)+1:length(full)
            isapprox(sum(view(expected,outside)),extra_n;rtol=1e-10,atol=0.) &&
                isapprox(dot(view(full,outside),view(expected,outside)),extra_q;rtol=1e-10,atol=0.) || return false
        end
        if haskey(supply,"renewals_per_s")
            # Replay turnover in the same normalized units as the burn.
            # Older receipts only carried the instantaneous inventory.
            if haskey(supply,"instantaneous_shell_atoms")
                # Reconstruct from (n,T,V), not by dividing an already
                # rounded atom count back into an FP population.
                budget=normalized.*(window["end_s"]*turnover[j]).*atom_unit
                all(isapprox.(available,budget;rtol=1e-12,atol=0.)) ||
                    return rejected("species $j turnover budget does not replay")
                initial=available
            else
                initial=initial.*(window["end_s"]*turnover[j])
            end
        elseif haskey(supply,"instantaneous_shell_atoms")
            return false
        end
        # Apply the same unit change as the burn before the time
        # integral. Keep the observed physical flux as an independent
        # constraint on the total number and energy of the debit.
        physical=area.*view(incoming.rates,:,j)
        rate=(area/atom_unit).*view(incoming.rates,:,j)
        debited=rate.*atom_unit
        isapprox(sum(physical),sum(debited);rtol=1e-12,atol=0.) &&
            isapprox(dot(edges,physical),dot(edges,debited);rtol=1e-12,atol=0.) || return false
        used=(window["end_s"].*rate).*atom_unit
        tolerance=max(1e-12,8steps*eps(Float64))
        for b in eachindex(edges)
            abs(final[b]+used[b]-initial[b])<=tolerance*max(initial[b],used[b],floatmin(Float64)) ||
                return rejected("species $j node $b stock $(initial[b]), debit $(used[b]), remaining $(final[b])")
        end
        cap=density*f*sqrt(kT/(2π*masses[j]))
        for b in eachindex(edges)
            n=incoming.n[b,j];q=incoming.q[b,j]
            iszero(n) && iszero(q) && continue
            hi=b==length(edges) ? Inf : edges[b+1]
            maxwell_return_feasible(edges[b],hi,kT,cap,n,q).qualified ||
                return rejected("species $j bin $b violates the Maxwellian energy envelope")
        end
    end
    true
end

function closed_sol_return_supply(edges,side,order,rows,grid,controls,source,volume,area,target,sol;
        finite_return=false)
    length(controls)==6 && all(x->isfinite(x)&&0<=x<=1,controls) || throw(ArgumentError("invalid burn controls for edge return"))
    scale=area/(volume*Edge.density_unit)
    flux=scale.*getproperty.(rows,:particle_flux_m2_s)
    power=scale/Edge.keV_J.*getproperty.(rows,:total_energy_flux_W_m2)
    puff=Edge.burn_neutral_puff(controls,source)
    expansion=1+16controls[4]
    upstream=flux[1]+flux[2]
    ion_power=power[1]+power[2]
    min(upstream,power[3],ion_power)>0 || throw(DomainError((;
        upstream_ions_s=upstream*volume*Edge.density_unit,
        upstream_electron_W=power[3]*volume*Edge.density_unit*Edge.keV_J,
        upstream_ion_W=ion_power*volume*Edge.density_unit*Edge.keV_J),
        "the two-stream SOL requires positive upstream particle and heat supply"))
    edge=Edge.solve_sol(upstream,power[3],ion_power,puff,expansion,volume,target,sol;
        fuel_mass_kg=grid.fuel.effective_mass_kg)
    te,ti=first(edge.te),first(edge.ti)
    face_area=target*(1+(expansion-1)*.5/sol.cells)
    sound=Edge.bohm_sheath(te,ti;mass=grid.fuel.effective_mass_kg).sound_m_s
    density=first(edge.flux)*volume*Edge.density_unit/(face_area*(.45+.55/sol.cells)*sound)
    local_mix=Edge.sol_isotope_transport(edge,collect(flux[1:2]),puff,grid.fuel.deuterium_fraction)
    d=local_mix.first_ion_fraction[1]
    0<=d<=1 || throw(DomainError((;deuterium_fraction=d,net_ion_flux=flux[1:2],puff),
        "the net isotope outflow and external neutral supply cannot sustain a nonnegative SOL isotope inventory"))
    first_cell_volume=face_area*sol.connection_m/sol.cells
    donor=zeros(length(edges),3);violations=NamedTuple[];grid_gaps=NamedTuple[]
    tail_atoms=zeros(3);tail_energy_J=zeros(3)
    for (j,k,f,T) in zip(1:3,(1,2,4),(d,1-d,1.),(ti,ti,te))
        temperature=T*Edge.e_C
        unit=density*f*sqrt(temperature/(2π*rows[j].mass_kg))
        mean_keV=1.5T/1000
        phase_volume=view(grid.volumes,:,k)
        upper_keV=dot(grid.energy,phase_volume)/sum(phase_volume)
        if f>0
            if first(grid.energy)<mean_keV<upper_keV
                # The receipt carries the exact nodal energies in joules.
                # Construct its donor on that same grid, avoiding a change
                # of inverse temperature in the far tail on keV conversion.
                speed=sqrt.(2 .* edges ./ rows[j].mass_kg)
                dv=speed[2]/2
                phase=(speed.+dv).^3 .- max.(0.,speed.-dv).^3
                atoms=density*f*first_cell_volume
                donor[:,j].=thermal_shell_population(edges,phase,atoms/(volume*Edge.density_unit),1.5temperature)
            elseif finite_return && mean_keV>=upper_keV
                # The finite-return solver enforces both the spectral cap
                # and the actual nodal balance after excluding this tail.
                full=sol_donor_support(edges,temperature)
                v=sqrt.(2 .* full ./ rows[j].mass_kg)
                dv=v[2]/2
                phase=(v.+dv).^3 .- max.(0.,v.-dv).^3
                atoms=density*f*first_cell_volume
                atom_unit=volume*Edge.density_unit
                pop=thermal_shell_population(full,phase,atoms/atom_unit,1.5temperature)
                donor[:,j].=view(pop,eachindex(edges))
                outside=length(edges)+1:length(full)
                tail_atoms[j]=sum(view(pop,outside))*atom_unit
                tail_energy_J[j]=dot(view(full,outside),view(pop,outside))*atom_unit
                isapprox(sum(pop)*atom_unit,atoms;rtol=1e-12) &&
                    isapprox(dot(full,pop)*atom_unit,1.5temperature*atoms;rtol=1e-12) ||
                    throw(DomainError(temperature,"extended SOL donor inventory does not close"))
            else
                push!(grid_gaps,(;species=("D","T","electron")[j],required_mean_keV=mean_keV,
                    maximum_thermal_mean_keV=upper_keV,upper_node_keV=last(grid.energy)))
            end
        end
        for b in eachindex(edges)
            n=side.particle_m2_s[b,order[j],2];q=side.energy_W_m2[b,order[j],2]
            iszero(n) && iszero(q) && continue
            hi=b==length(edges) ? Inf : edges[b+1]
            check=maxwell_return_feasible(edges[b],hi,temperature,unit,n,q)
            check.qualified || push!(violations,(;species=("D","T","electron")[j],bin=b,lower_J=edges[b],
                upper_J=hi,required_particles=n,required_energy=q,check...))
        end
    end
    evidence=(;target_recycling_fraction=sol.recycling,qualified=isempty(violations)&&isempty(grid_gaps),violations,grid_gaps,temperature_eV=(;electron=te,ion=ti),density_m3=density,
        deuterium_fraction=d,first_cell_volume_m3=first_cell_volume,sol_residual=edge.residual,
        available_shell_atoms=collect.(eachcol(donor.*(volume*Edge.density_unit))),
        model="upstream SOL Maxwellian with zero perpendicular drift; finite tagged inventory over this integration, without replenishment")
    if any(>(0),tail_atoms)
        evidence=merge(evidence,(;excluded_tail=(;atoms=tail_atoms,energy_J=tail_energy_J)))
    end
    (;donor,evidence,throughput=first(edge.flux)*volume*Edge.density_unit)
end

function require_sol_return_grid(evidence)
    isempty(evidence.grid_gaps) || throw(DomainError(evidence.grid_gaps,SOL_RETURN_GRID_REASON))
end

function require_radial_donor(evidence)
    if !isempty(evidence.violations)
        throw(DomainError((;failed_bins=length(evidence.violations),first_bin=first(evidence.violations)),SOL_RETURN_CAPACITY_REASON))
    end
    isempty(evidence.grid_gaps) || throw(DomainError(evidence.grid_gaps,SOL_RETURN_GRID_REASON))
end

function accepted_maxwell_fraction(lo,hi,temperature,unit,n,q,limit)
    limit<=0 && return 0.
    capacity=maxwell_return_feasible(lo,hi,temperature,unit,n,q)
    energy_limit=iszero(q) ? 1. : capacity.available_energy/q
    limit=min(limit,capacity.available_particles/n,energy_limit)
    limit<=0 && return 0.
    feasible(f)=maxwell_return_feasible(lo,hi,temperature,unit,f*n,f*q).qualified
    feasible(limit) && return limit
    lower,upper=0.,limit
    for _ in 1:48
        middle=(lower+upper)/2
        if feasible(middle)
            lower=middle
        else
            upper=middle
        end
    end
    lower
end

# Reproject the *rounded* extensive moments. Near a node the difference
# q-lo*n can lose far more than one ulp of the hot population. Bound both
# the actual grid debit and the two barycentric numerators before division.
function return_node_debits(lo,hi,n,q)
    iszero(n) && return (0.,0.)
    isinf(hi) && return (n,0.)
    h=hi-lo
    hot=n*clamp((q/n-lo)/h,0.,1.)
    upper(x)=x<=0 ? 0. : min(n,nextfloat(nextfloat(x)/h))
    (max(n-hot,upper(fma(hi,n,-q))),max(hot,upper(fma(-lo,n,q))))
end

function finite_node_fraction(lo,hi,n,q,cold_budget,hot_budget,limit)
    f=limit
    for _ in 1:precision(Float64)
        count,work=n*f,q*f
        cold,hot=return_node_debits(lo,hi,count,work)
        cold<=cold_budget && hot<=hot_budget && return (;f,cold,hot)
        # Leave space for rounding n*f and q*f on BOTH sides of the
        # shared node. Charge all rejected moments back to the request.
        guard=isinf(hi) ? eps(count) : (eps(work)+hi*eps(count))/(hi-lo)
        ratio(x,b)=x<=b ? 1. : b/(x+guard)
        f=max(0.,prevfloat(f*min(ratio(cold,cold_budget),ratio(hot,hot_budget))))
    end
    throw(DomainError((lo,hi,n,q,cold_budget,hot_budget),"finite node allocation did not converge"))
end

function limit_sol_return_bins(edges,incoming,supply,masses,inventory_rate_scale)
    n,q,m2=copy(incoming.n),copy(incoming.q),copy(incoming.m2)
    remaining=supply.donor.*inventory_rate_scale
    evidence=supply.evidence
    d=evidence.deuterium_fraction
    temperatures=evidence.temperature_eV
    for (j,f,T) in zip(axes(n,2),(d,1-d,1.),(temperatures.ion,temperatures.ion,temperatures.electron))
        temperature=T*Edge.e_C
        unit=evidence.density_m3*f*sqrt(temperature/(2π*masses[j]))
        for b in eachindex(edges)
            count,work=n[b,j],q[b,j]
            iszero(count) && continue
            lo=edges[b];terminal=b==lastindex(edges)
            hi=terminal ? Inf : edges[b+1]
            # A finite receiver grid can represent an open tail only at its
            # final node. Charge the unresolved tail to the unsupplied flux.
            hot=terminal ? 0. : count*clamp((work/count-lo)/(hi-lo),0.,1.)
            cold=count-hot
            cold_limit=iszero(cold) ? 1. : remaining[b,j]/cold
            hot_limit=iszero(hot) ? 1. : remaining[b+1,j]/hot
            limit=terminal && work>lo*count ? 0. : min(1.,cold_limit,hot_limit)
            fraction=accepted_maxwell_fraction(lo,hi,temperature,unit,count,work,limit)
            allocation=finite_node_fraction(lo,hi,count,work,remaining[b,j],
                terminal ? 0. : remaining[b+1,j],fraction)
            n[b,j]*=allocation.f;q[b,j]*=allocation.f;m2[b,j]*=allocation.f
            remaining[b,j]-=allocation.cold
            terminal || (remaining[b+1,j]-=allocation.hot)
        end
    end
    (;n,q,m2)
end

function supply_limited_open_return(s,setup,rows,controls,dt,duration)
    edges=s.g.energy.*Edge.keV_J
    side=setup.side;order=setup.order
    requested=(;n=side.particle_m2_s[:,order,2],q=side.energy_W_m2[:,order,2],
        m2=side.second_energy_moment_J2_m2_s[:,order,2])
    accepted=requested
    scale=s.area/(s.volume*Edge.density_unit)
    # A stationary open stream can spend at most its replenishment rate.
    # Track the integrated rate budget, never add a second copy of the stock.
    passing_s=s.area.*[rows[j].particle_flux_m2_s-setup.rows[j].particle_flux_m2_s for j in 1:3]
    passing_W=s.area.*[rows[j].total_energy_flux_W_m2-setup.rows[j].total_energy_flux_W_m2 for j in 1:3]
    emitted=setup.emission.particle_m2_s[:,order,2]
    emitted_q=setup.emission.energy_W_m2[:,order,2]
    # Leave room for repeated floating-point decrements of each occupied node.
    debits=ceil(duration/dt)
    inventory_fraction=1-8eps(Float64)*debits
    inventory_fraction>0 || throw(ArgumentError("open radial window exceeds the resolved inventory step count"))
    masses=getproperty.(rows,:mass_kg)
    sum_bins(x)=vec(sum(x;dims=1))
    deficit(x,y)=(;particles=sum_bins(x.n.-y.n),energy=sum_bins(x.q.-y.q))
    requested_failures=NamedTuple[]
    # Allow a complete binary64 contraction of the active set. Each pass
    # solves the upstream balances again; never accept an iteration count.
    for iteration in 1:precision(Float64)
        blocked=deficit(requested,accepted)
        # Elastic specular return of the excess outgoing charge, independent
        # of energy. Both ion species see the same reflection probability.
        charge=blocked.particles[1]+blocked.particles[2]-blocked.particles[3]
        cols=charge>0 ? (1:2) : (3:3)
        capacity=sum(view(emitted,:,cols))
        abs(charge)<=capacity || throw(DomainError((charge,capacity),"insufficient outward current for ambipolar reflection"))
        reflection=zeros(3)
        iszero(charge) || (reflection[cols].=abs(charge)/capacity)
        reflected_n=reflection.*sum_bins(emitted)
        reflected_q=reflection.*sum_bins(emitted_q)
        missing=(;particles=blocked.particles.-reflected_n,energy=blocked.energy.-reflected_q)
        net=[merge(row,(;particle_flux_m2_s=row.particle_flux_m2_s+missing.particles[j],
            total_energy_flux_W_m2=row.total_energy_flux_W_m2+missing.energy[j])) for (j,row) in pairs(rows)]
        # A closed tube has no passing source. An inward net isotope current
        # has zero renewal and cannot serve as a directed inlet to the SOL.
        # Remove that return from the trial only, then re-solve the reflected
        # charge and heat balance. The full request stays in the deficit.
        if !s.radial_moments.open_parallel && any(j->net[j].particle_flux_m2_s<0,1:2)
            next=map(copy,accepted)
            for j in 1:2
                net[j].particle_flux_m2_s<0 || continue
                for field in next
                    fill!(view(field,:,j),0.)
                end
            end
            next.n==accepted.n && throw(DomainError(net,"no directed SOL isotope inlet after withholding returns"))
            accepted=next
            continue
        end
        admitted=(;particle_m2_s=cat(accepted.n,accepted.n;dims=3),energy_W_m2=cat(accepted.q,accepted.q;dims=3))
        supply=closed_sol_return_supply(edges,admitted,1:3,net,s.g,controls,s.shell_cold_fuel,
            s.volume,s.area,s.area0,s.sol_cells;finite_return=true)
        require_sol_return_grid(supply.evidence)
        # Open ends supply passing particles. A closed surface supplies only
        # the actual net radial stream after reflection, never a mirror loss.
        if !s.radial_moments.open_parallel
            passing_s=s.area.*getproperty.(net,:particle_flux_m2_s)
            passing_W=s.area.*getproperty.(net,:total_energy_flux_W_m2)
        end
        begin
            ev=supply.evidence
            d=ev.deuterium_fraction
            renewal=map(1:3,(d,1-d,1.),(ev.temperature_eV.ion,ev.temperature_eV.ion,ev.temperature_eV.electron)) do j,f,T
                iszero(f) && return 0.
                # Net inward flow cannot replenish that species. A zero
                # donor forces the active set to debit the full unmet
                # request, then solve again with reflection and signed
                # fluxes. Never truncate the signed moments themselves.
                rate=min(f*supply.throughput,passing_s[j],passing_W[j]/(1.5T*Edge.e_C))
                isfinite(rate) || throw(DomainError(rate,"nonfinite return supply"))
                max(0.,rate)/(f*ev.density_m3*ev.first_cell_volume_m3)
            end
            all(x->isfinite(x)&&x>=0,renewal) || throw(DomainError(renewal,"invalid SOL turnover"))
            donor=supply.donor.*transpose(duration.*renewal)
            supply=(;donor,evidence=merge(ev,
                (;model="steady SOL turnover limited by particle and energy supply",
                instantaneous_shell_atoms=ev.available_shell_atoms,
                available_shell_atoms=collect.(eachcol(donor.*(s.volume*Edge.density_unit))),
                renewals_per_s=renewal,axial_throughput_s=supply.throughput,passing_s,passing_W)))
        end
        if iteration==1
            requested_failures=supply.evidence.violations
        end
        # In the Maxwellian tail, multiplying by a relative guard alone
        # can round back to exactly the same subnormal. Budget one absolute
        # rounding interval for each conversion and each physical debit.
        # The physical stock stays unchanged; blocked flux goes through
        # the same ambipolar reflection and unserved energy accounting.
        budget=max.(0.,inventory_fraction.*supply.donor .- (8debits*nextfloat(0.)))
        # A subnormal stock loses the relative precision required by
        # repeated per-step withdrawal. Keep every atom in the receipt
        # but offer none of that node to the active set. Re-solve for
        # the unserved return, energy and compensating reflected current.
        for i in eachindex(budget)
            stock=supply.donor[i]
            isfinite(stock) && stock>=0 || throw(DomainError(stock,"invalid SOL inventory"))
            issubnormal(stock) && (budget[i]=0.)
        end
        if supply.evidence.qualified
            incoming=directional_radial_nodes(edges,accepted.n,accepted.q,accepted.m2).rates
            if all(duration.*(scale.*incoming).<=budget) &&
                    all((incoming.==0).|(budget.>0))
                limitation=if iteration==1
                    nothing
                else
                    (;model="finite ambipolar Maxwellian return with through-flow and elastic reflection",duration_s=duration,
                        iterations=iteration,requested_infeasible_bins=requested_failures,
                        applied=(;particles=collect.(eachcol(accepted.n)),energy=collect.(eachcol(accepted.q)),
                            second_energy_moment=collect.(eachcol(accepted.m2))),
                        unsupplied_particles_m2_s=blocked.particles,unsupplied_energy_W_m2=blocked.energy,
                        reflection_fraction=reflection,reflected_particles_m2_s=reflected_n,reflected_energy_W_m2=reflected_q,
                        allowance_W=s.area*(sum(blocked.energy)+sum(reflected_q)))
                end
                return (;supply,incoming,limitation,missing,reflection)
            end
        end
        # The extensive check reprojects the two moments after scaling.
        # Reserve roundoff on binding constraints (including shared nodes)
        # before recomputing the temperature-dependent Maxwellian capacity.
        next=limit_sol_return_bins(edges,accepted,merge(supply,(;donor=budget)),masses,inv(duration*scale))
        rates=directional_radial_nodes(edges,accepted.n,accepted.q,accepted.m2).rates
        exhausted=duration.*(scale.*rates).>=budget
        for j in axes(next.n,2),b in axes(next.n,1)
            next.n[b,j]>0 || continue
            binding=next.n[b,j]<accepted.n[b,j] || exhausted[b,j] ||
                (b<length(edges) && exhausted[b+1,j]) ||
                any(v->v.species==("D","T","electron")[j] && v.bin==b,supply.evidence.violations)
            if binding
                # Scaling the two moments separately can move the mean
                # toward an exhausted endpoint even as the count falls.
                margin=1-128eps(Float64)
                if b<length(edges)
                    lo,hi=edges[b],edges[b+1]
                    n,q=next.n[b,j],next.q[b,j]
                    cold,hot=return_node_debits(lo,hi,n,q)
                    margin=finite_node_fraction(lo,hi,n,q,cold,hot,margin).f
                end
                next.n[b,j]*=margin;next.q[b,j]*=margin;next.m2[b,j]*=margin
            end
        end
        # When the returning stream is itself neutral, retain the
        # largest paired return permitted by both donor populations.
        # Reduce each ion isotope proportionally, with its original
        # energy moments. Unpaired currents still require reflection.
        ions(x)=sum(view(x.n,:,1:2))
        electrons(x)=sum(view(x.n,:,3))
        if ions(requested)==electrons(requested)
            ni,ne=ions(next),electrons(next)
            keep=min(ni,ne)
            for j in 1:3
                count=j==3 ? ne : ni
                count>keep || continue
                for field in (next.n,next.q,next.m2)
                    view(field,:,j).*=keep/count
                end
            end
        end
        if next.n==accepted.n || iteration==precision(Float64)
            throw(DomainError((;iteration,violations=supply.evidence.violations,
                excess=maximum(duration*scale.*rates.-inventory_fraction.*supply.donor)),
                "open SOL active set did not resolve the measured return"))
        end
        accepted=next
    end
    throw(DomainError(duration,"finite SOL donor and the applied return did not reach a mutually feasible exchange"))
end

"""Bind a frozen radial return to the SOL supplied by this window's axial and radial streams."""
function open_radial_burn_support(s,pop,dt,duration,controls)
    face=s.radial_moments
    setup=face.open_donor
    setup===nothing && return s
    grid=s.g
    ni=sum(view(pop,:,1:2))
    ti=(2/3)*Edge.energy_moment(grid,view(pop,:,1:2))/ni
    electron=view(pop,:,4)
    electron_mean=dot(grid.energy,electron)/sum(electron)
    passing=face.open_parallel && s.transport.loss_cone>0 ? Edge.mirror_escape_rate(ni,ti,(2/3)*electron_mean,s,dt;radial_rate=0.) : 0.
    removal=passing/(1+dt*passing)
    nD,nT=(sum(view(pop,:,k))*removal for k in 1:2)
    eD,eT=(dot(grid.energy,view(pop,:,k))*removal for k in 1:2)
    number=[nD,nT,nD+nT];work=[eD,eT,(nD+nT)*electron_mean]
    scale=s.area/(s.volume*Edge.density_unit)
    rows=[merge(row,(;particle_flux_m2_s=row.particle_flux_m2_s+number[j]/scale,
        total_energy_flux_W_m2=row.total_energy_flux_W_m2+work[j]*Edge.keV_J/scale)) for (j,row) in pairs(setup.rows)]
    trace=merge(face.face,(;initial_passing_particles_m2_s=number./scale,initial_passing_energy_W_m2=work.*(Edge.keV_J/scale),
        donor_initial_step_s=dt,loss_cone=s.transport.loss_cone))
    try
        rows[1].particle_flux_m2_s+rows[2].particle_flux_m2_s>0 && rows[3].total_energy_flux_W_m2>0 &&
            rows[1].total_energy_flux_W_m2+rows[2].total_energy_flux_W_m2>0 ||
            throw(DomainError(rows,"combined passing and radial streams cannot sustain the upstream SOL"))
        # Cold injection enters the SOL balance, never the hot return inventory.
        limit=supply_limited_open_return(s,setup,rows,controls,dt,duration)
        supply=limit.supply
        exchange=face.directional_exchange
        if get(setup,:radial_boundary_law,:prescribed_flux)===:axial_funded_effusion
            # The Maxwellian budget is an upper envelope, not a source.
            # In the burn, additionally debit each gross return against
            # the same isotope's actual axial count and kinetic work in
            # that step. Neither initial stock nor another species pays.
            face.open_parallel && passing>0 && hasproperty(supply.evidence,:renewals_per_s) ||
                throw(DomainError(passing,"no axial reservoir for collisional return"))
            trace=merge(trace,(;radial_boundary_law="axial_funded_effusion"))
            exchange=merge(exchange,(;axial_funding=true,adjacent_projection=true))
        elseif limit.limitation!==nothing && !setup.allow_return_adjustment
            throw(DomainError(limit.limitation,"measured return exceeds spectral or integrated SOL supply"))
        end
        if limit.limitation!==nothing
            exchange=merge(exchange,(;inward=scale.*limit.incoming,
                outward=exchange.outward.*transpose(1 .-limit.reflection)))
            faces=face.particles_per_s.+scale.*limit.missing.particles
            power=face.energy_keV_per_s.+(scale/Edge.keV_J).*limit.missing.energy
            rates=exchange.outward.-exchange.inward
            gross=exchange.outward.+exchange.inward
            defect(x,y,g)=maximum(abs.(x.-y)./max.(g,floatmin(Float64)))
            number=defect(vec(sum(rates;dims=1)),faces,vec(sum(gross;dims=1)))
            energy=defect(rates'*grid.energy,power,gross'*grid.energy)
            charge=abs(faces[1]+faces[2]-faces[3])/max(maximum(abs,faces),floatmin(Float64))
            max(number,energy,charge)<=1e-12 || throw(DomainError((number,energy,charge),"finite SOL exchange failed conservation"))
            face=merge(face,(;particles_per_s=faces,energy_keV_per_s=power,nodal_rates=rates))
            trace=merge(trace,(;return_limitation=merge(limit.limitation,(;number,energy,charge))))
        end
        trace=merge(trace,(;edge_return_supply=supply.evidence))
        require_radial_donor(supply.evidence)
        exchange=merge(exchange,(;initial=supply.donor,remaining=copy(supply.donor)))
        applied_radial_exchange(s,merge(face,(;face=trace,directional_exchange=exchange)))
    catch err
        err isa DomainError || rethrow()
        face.on_flux_rejection===nothing || face.on_flux_rejection((;trace...,rejection_reason=err.msg,
            failed_measurement=err.val,discrete_burn_inventory_available=true))
        rethrow()
    end
end
