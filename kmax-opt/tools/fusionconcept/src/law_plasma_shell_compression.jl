# A fixed volume may also carry a cycle. The declarations identify
# sampling times only. Repetition must be measured on accepted states.
function shell_fixed_cycle(config)
    declarations=[config[k] for k in ("cycle_evaluation","system_cycle","operating_cycle") if haskey(config,k)]
    isempty(declarations) && return nothing
    cycle=first(declarations)
    cycle isa AbstractDict && all(==(cycle),declarations) ||
        throw(ArgumentError("inconsistent shell cycle declarations"))
    if haskey(config,"radial_dynamics")
        cycle==shell_cycle_contract(config["radial_dynamics"],config["run"]) ||
            throw(ArgumentError("moving geometry and drive cycle differ"))
        return nothing
    end
    edges=get(cycle,"phase_edges_s",nothing)
    n=get(cycle,"cycles",nothing)
    edges isa AbstractVector && length(edges)==5 && all(card_number,edges) && iszero(first(edges)) &&
        all(diff(edges).>0) && n isa Integer && !(n isa Bool) && n>=2 &&
        get(cycle,"phase_names",nothing)==["preparation","operation","recovery","reset"] &&
        isfinite(last(edges)*Float64(n)) || throw(ArgumentError("invalid fixed-volume cycle"))
    cycle
end

function shell_cycle_stops(cycle,end_time;allow_prefix=false)
    edges=cycle["phase_edges_s"]
    n=cycle["cycles"]
    period=last(edges)
    span=period*n
    isapprox(span,end_time;rtol=1e-12,atol=0) || (allow_prefix && 0<end_time<span) ||
        throw(ArgumentError("the cycle clock must cover the entire task"))
    [k*period+dt for k in 0:min(n-1,floor(Int,end_time/period)) for dt in edges[2:end]
        if k*period+dt<end_time && !isapprox(k*period+dt,end_time;rtol=1e-12,atol=0)]
end

# The solver must land on both ends of each absolute-time drive ramp,
# including windows projected from a later observation phase.
function shell_drive_stops(config,start_s,end_time)
    stops=Float64[]
    for drive in (get(config,"rf",Dict()),get(config,"end_rf",Dict()),get(config,"beam",Dict()),
            get(get(config,"dt_fuel",Dict()),"external_SOL_neutral_source",Dict()))
        for (edge,sign) in (("startup",1),("shutdown",-1))
            haskey(drive,edge*"_s") || continue
            point=drive[edge*"_s"]
            for t in (point,point+sign*drive[edge*"_ramp_s"])
                start_s<t<end_time && push!(stops,t)
            end
        end
    end
    sort!(unique!(stops))
end

function shell_cycle_period(spec,duration_s)
    period=Float64(spec["period_s"])
    cycles=spec["cycles"]
    isfinite(period) && period/4>0 && cycles isa Integer && !(cycles isa Bool) && cycles>=2 &&
        isapprox(period*cycles,duration_s;rtol=1e-12,atol=0) ||
        throw(ArgumentError("the declared radial cycle must cover the complete audit window"))
    period
end

function shell_cycle_contract(spec,run)
    period=shell_cycle_period(spec,run["duration_s"])
    phase_lengths=period/(4run["step_s"])
    isapprox(phase_lengths,round(phase_lengths);atol=1e-12,rtol=0) && phase_lengths>=1 ||
        throw(ArgumentError("every radial cycle phase edge must be on the time grid"))
    Dict("cycles"=>spec["cycles"],"phase_edges_s"=>[period*j/4 for j in 0:4],
        "phase_names"=>["preparation","operation","recovery","reset"])
end

using LinearAlgebra: Symmetric, SymTridiagonal, isposdef, eigen, dot, normalize, I

# Thin-wall Galerkin equations (ThinCurr formulation, Nuclear Fusion,
# doi:10.1088/1741-4326/ad0bcf) specialized to a moving circular cylinder.
# K = -e_theta d_z psi + e_z d_theta psi/r. An independent circulating
# current per axial band spans m=0. For m>0 the end potentials vanish.
# Fourier modes decouple in L,R, but the winding drive is fully 3D.
function cylindrical_sheet_block(r,length_m,n,m,order;radial_derivative=false)
    all(x->isfinite(x) && x>0,(r,length_m)) && n>=2 && m>=0 && order>=2 ||
        throw(ArgumentError("invalid cylindrical sheet mesh"))
    F=FusionConceptStage01
    h=length_m/n
    norm_angle=m==0 ? 2π : π
    # The Green kernel is weakly singular. Integrate the common axial
    # coordinate analytically; use a Duffy map at each coincident corner.
    nodes,w=F.Physics._law_poynting_gauss(order)
    block=zeros(n,n)
    hat=zeros(n+1,n+1)
    for gap=0:n-1
        g=ll=lr=rl=rr=0.
        for side in (-1,1)
            corner=gap==0 || (gap==1 && side<0)
            for i in eachindex(nodes),j in eachindex(nodes),part in 1:(corner ? 2 : 1)
                u,v=nodes[i],nodes[j]
                s,t=corner ? (part==1 ? (u,u*v) : (u*v,u)) : (u,v)
                x=side*(corner && gap==1 ? 1-s : s)
                z=h*(gap+x)
                denom=hypot(z,2r*sinpi(t/2))
                c=w[i]*w[j]*(corner ? u : 1.)*cospi(m*t)/denom
                width=1-abs(x)
                # Differentiate the Green kernel at fixed material
                # coordinates. The azimuthal pair also differentiates
                # both circumference factors. The axial pair does not.
                ratio=radial_derivative ? (2r*sinpi(t/2)/denom)^2 : 0.
                g+=c*width*cospi(t)*(radial_derivative ? (2-ratio)/r : 1.)
                m==0 && continue
                radial_derivative && (c*= -ratio/r)
                # y,y+x in [0,1]. The remaining integral has degree 2.
                a=(1+x)/2;b=(1-x)/2
                ab=a*b+width^2/12
                ll+=c*width*(1-a-b+ab)
                lr+=c*width*(b-ab)
                rl+=c*width*(a-ab)
                rr+=c*width*ab
            end
        end
        for j=1:n-gap
            i=j+gap
            block[i,j]=block[j,i]=g
            m==0 && continue
            for (p,q,x) in ((i,j,ll),(i,j+1,lr),(i+1,j,rl),(i+1,j+1,rr))
                hat[p,q]+=x
                gap>0 && (hat[q,p]+=x)
            end
        end
    end
    D=m==0 ? Matrix{Float64}(I,n,n) : [Float64((i==j+1)-(i==j)) for i=1:n,j=1:n-1]
    mass=m==0 ? zeros(n,n) : Matrix(SymTridiagonal(fill(2h/3,n-1),fill(h/6,n-2)))
    axial=m==0 ? zeros(n,n) : hat[2:n,2:n]
    L=(F.BENCHMARK_MU0*norm_angle/2).*(r^2*(D'*block*D)+m^2*h^2*axial)
    radial_derivative && return Symmetric(L)
    R=norm_angle.*((r/h)*(D'*D)+(m^2/r)*mass)
    isposdef(Symmetric(L)) && isposdef(Symmetric(R)) ||
        throw(DomainError(m,"unresolved inductive or ohmic sheet projection"))
    (;L=Symmetric(L),R=Symmetric(R),D)
end

# Winding linkage by A dot K. Its radial derivative is integrated
# independently with B and the swept surface, including axial currents.
function cylindrical_sheet_drive(coils,r,length_m,n,mmax,angles,order)
    P=FusionConceptStage01.Physics
    n>=2 && r>0 && length_m>0 && mmax>=0 && angles>2mmax && !isempty(coils) ||
        throw(ArgumentError("invalid winding projection"))
    h=length_m/n
    u,w=P._law_poynting_gauss(order)
    points=zeros(3,n*angles*order)
    circle=[sincospi((2j-1)/angles) for j=1:angles]
    for i=1:n,j=1:angles,k=1:order
        s,c=circle[j]
        points[:,k+order*(j-1+angles*(i-1))].=(r*c,r*s,h*(i-1+u[k])-length_m/2)
    end
    field=P.curve_coil_field(points,coils)
    A=field.vector_potential_T_m
    B=field.magnetic_field_T
    map(0:mmax) do m
        modes=m==0 ? 1 : 2
        d=m==0 ? n : n-1
        psi=zeros(d,modes);slope=zeros(d,modes)
        for j=1:angles
            s,c=circle[j]
            sn,cs=sincospi(m*(2j-1)/angles)
            for i=1:n,k=1:order
                loc=k+order*(j-1+angles*(i-1))
                a=c*A[2,loc]-s*A[1,loc]
                b=c*B[2,loc]-s*B[1,loc]
                da=r*B[3,loc]
                factor=w[k]*2π/angles
                if m==0
                    psi[i,1]+=factor*r*a
                    slope[i,1]+=factor*da
                    continue
                end
                for (idx,shape,sign) in ((i-1,1-u[k],1.),(i,u[k],-1.))
                    1<=idx<n || continue
                    for col in 1:2
                        y,dy=col==1 ? (cs,-m*sn) : (sn,m*cs)
                        psi[idx,col]+=factor*(sign*r*a*y+h*shape*dy*A[3,loc])
                        slope[idx,col]+=factor*(sign*da*y-h*shape*dy*b)
                    end
                end
            end
        end
        (;psi,slope)
    end
end

# Small displacements about the installed radius. Keep the entire
# Galerkin basis. L and R are frozen, while imposed linkage is affine
# with slope obtained from the swept 3D magnetic field. Check both
# approximations against moving-mesh linkage and resistance histories.
function shell_sheet_modes(g,r,circuit,spec)
    required=("axial_cells","max_harmonic","angular_cells","order","sheet_ohm",
        "initial_condition","winding_terminal","supply_efficiency")
    allowed=union(Set(required),Set(("supply_efficiency_error","switch_efficiency_error")))
    issubset(Set(required),Set(keys(spec))) && issubset(Set(keys(spec)),allowed) &&
        spec["initial_condition"]=="zero_eddy_current" &&
        spec["winding_terminal"]=="fixed_current_with_dump" ||
        throw(ArgumentError("incomplete sheet or winding declaration"))
    n,mmax,angles,order=(spec[k] for k in required[1:4])
    all(x->x isa Integer && !(x isa Bool),(n,mmax,angles,order)) && n>=2 &&
        mmax>=1 && angles>2mmax && order>=2 || throw(ArgumentError("invalid harmonic resolution"))
    length_m=g["length_m"]
    ohm=spec["sheet_ohm"];eta=spec["supply_efficiency"]
    all(card_number,(ohm,eta)) && 0<eta<=1 &&
        0<ohm*length_m/(2π*r)<=circuit["resistance_ohm"]*(1+4eps()) ||
        throw(ArgumentError("invalid winding efficiency or inconsistent axial sheet resistance"))
    drive=cylindrical_sheet_drive(shell_curve_coils(g),r,length_m,n,mmax,angles,order)
    modes=NamedTuple[]
    for m=0:mmax
        a=cylindrical_sheet_block(r,length_m,n,m,max(order,2m+4))
        d=drive[m+1]
        # Real generalized modes simultaneously diagonalize R and L.
        U=eigen(a.R,a.L).vectors
        for k in axes(U,2)
            u=normalize(U[:,k])
            u[argmax(abs.(u))]<0 && (u .*= -1)
            L=dot(u,a.L*u)
            R=ohm*dot(u,a.R*u)
            for j in axes(d.psi,2)
                slope=dot(u,d.slope[:,j])
                linkage=dot(u,d.psi[:,j])
                push!(modes,(;m,k,j,L,R,slope,linkage,u))
            end
        end
    end
    modes
end

# Backward-Euler state increments with midpoint current in Faraday's
# law. The power on the fixed-current terminal is d(I*Psi_ext)/dt.
# Its negative part is rejected by the dump. No sale to the grid.
function bind_winding_sheet!(sheet,g,r,circuit,step,displacement,drive_speed,
        scalar_store,x,p,process,exchange,port)
    modes=shell_sheet_modes(g,r,circuit,sheet)
    v="rate:liner_displacement"
    half=x("sheet_half_step","scale","s",step;factor=.5)
    mid=x("sheet_offset_mid","subtract","m",displacement,
        x("sheet_half_displacement","multiply","m",half,v))
    forces=String[];losses=String[];powers=String[]
    for (i,a) in enumerate(modes)
        id="sheet_"*string(i)
        L=p(id*"_L","H",a.L)
        R=p(id*"_R","Ohm",a.R)
        b=p(id*"_flux_gradient","Wb/m",a.slope)
        base=p(id*"_linkage","Wb",a.linkage)
        # Evolve total linkage relative to the cold position. Faraday's
        # equation now has only the resistive drop on the right. The
        # winding displacement is included once, in the current map.
        name=id*"_flux"
        flux=scalar_store(name,"magnetic_flux","Wb",0.;region="radial_liner",domain="signed",
            scale=a.L*max(abs(a.slope)*drive_speed/a.R,1.),initial_rate_guess=0.)
        dflux="rate:"*name
        half_flux=x(id*"_half","multiply","Wb",half,dflux)
        avg_flux=x(id*"_flux_mid","subtract","Wb",flux,half_flux)
        applied=x(id*"_offset","multiply","Wb",b,mid)
        self=x(id*"_self","subtract","Wb",avg_flux,applied)
        I=x(id*"_mid","divide","A",self,L)
        drop=x(id*"_ohmic","multiply","V",I,R)
        motion=x(id*"_motion","multiply","V",b,v)
        di=x(id*"_current_rate","divide","A/s",x(id*"_emf","subtract","V",dflux,motion),L)
        process(id*"_faraday","source",[(name,-1.0,"1")],["V"=>drop],
            "out"=>benchmark_node("scale","V","scalar","\$V"))
        push!(forces,x(id*"_force","multiply","N",b,I))
        push!(losses,x(id*"_heat","multiply","W",drop,I))
        psi=x(id*"_mid_linkage","add","Wb",base,applied)
        push!(powers,x(id*"_terminal","add","W",x(id*"_transformer","multiply","W",psi,di),
            x(id*"_motional","multiply","W",I,motion)))
    end
    function total(id,unit,refs)
        reduce(enumerate(refs[2:end]);init=first(refs)) do left,item
            i,right=item
            x(id*(i==length(refs)-1 ? "" : "_partial_"*string(i)),"add",unit,left,right)
        end
    end
    force=total("sheet_force","N",forces)
    heat=total("sheet_heat","W",losses)
    power=total("sheet_terminal","W",powers)
    id="sheet_field_change"
    scalar_store(id,"energy","J",0.;region="radial_liner",domain="signed",
        scale=max(1.,sum(abs(a.linkage*a.slope)*drive_speed/a.R for a in modes)),initial_rate_guess=0.)
    work=x("sheet_work","multiply","W",force,v)
    exchange("sheet_force_work",id,"liner_heat",work)
    port("sheet_heat_rejection",id,heat,"loss")
    draw=x("sheet_draw","scale","W",x("sheet_positive","maximum","W",power,p("sheet_zero","W",0.));
        factor=inv(sheet["supply_efficiency"]))
    dump=x("sheet_dump","subtract","W",draw,power)
    port("sheet_winding_supply",id,draw,"input";category="electric")
    port("sheet_terminal_rejection",id,dump,"loss")
    force
end

function shell_radial_meter_parameters(parameters)
    available=Set(row["id"] for row in parameters)
    controls=("radial_bias_force","radial_force_amplitude","radial_period","radial_bias_voltage","radial_voltage_amplitude")
    services=("radial_reference_radius","radial_axial_energy_reference","radial_drag","radial_zero_force","radial_inductance_scale",
        "radial_force_inductance_scale","radial_return_radius","radial_current_scale_squared","radial_current_scale")
    (;controls=[id for id in controls if id in available],services=[sort([id for id in available if startswith(id,"radial_sheet_")]);[id for id in services if id in available]])
end

"""Radial work and coaxial co-energy on a common lumped liner force balance."""
function bind_shell_compression!(spec,g,geometry,field,ue,ui,scalar_store,parameter,compute,
        process,boundary,integrate,obs,energy_offsets;recovery=nothing,module_limit=nothing,step_s=nothing)
    g["metric"]=="cylindrical" || throw(ArgumentError("radial motion requires cylindrical volume and area measures"))
    radius=last(geometry.edges)
    drag=Float64(spec["drag_N_s_m"])
    isfinite(drag) && drag>0 || throw(ArgumentError("radial liner drag must be strictly positive"))
    scheme=get(spec,"axial_work_scheme","endpoint")
    scheme in ("endpoint","discrete_gradient") || throw(ArgumentError("unknown axial work scheme"))
    discrete=scheme=="discrete_gradient"
    circuit=get(spec,"coaxial_circuit",nothing)
    method=circuit===nothing ? "endpoint" : get(circuit,"work_scheme","endpoint")
    method in ("endpoint","discrete_gradient") || throw(ArgumentError("unknown coaxial work scheme"))
    linked=method=="discrete_gradient"
    if linked
        get(spec,"step_method","backward_euler")=="backward_euler" &&
            step_s isa Real && isfinite(step_s) && step_s>0 ||
            throw(ArgumentError("discrete flux work requires fixed backward Euler steps"))
        get(spec,"frozen_axial_flux",false) && !discrete &&
            throw(ArgumentError("moving coaxial and frozen axial fields require consistent discrete work"))
    end
    if discrete
        get(spec,"frozen_axial_flux",false) && get(spec,"step_method","backward_euler")=="backward_euler" &&
            step_s isa Real && isfinite(step_s) && step_s>0 ||
            throw(ArgumentError("discrete axial work requires frozen flux and fixed backward Euler steps"))
    end
    drive_speed=max(abs(spec["bias_force_N"]),abs(spec["bias_force_N"]+spec["pulse_force_N"]))/drag
    # Solve for the displacement so sub-nanometre accepted increments can
    # be balanced without subtracting two independently rounded bore radii.
    # Resolve its rate at the applied force/drag scale. The independent
    # inventory reference and the DAE acceptance tolerance are unchanged.
    displacement=scalar_store("liner_displacement","geometry_displacement","m",0.0;
        region="radial_liner",domain="signed",lower_bound=nextfloat(-radius),
        rate_scale=isfinite(drive_speed) && drive_speed>0 ? drive_speed : nothing,
        initial_rate_guess=(discrete || linked) ? 0.0 : nothing)
    liner=scalar_store("liner_heat","energy","J",spec["liner_thermal_inventory_J"];region="radial_liner")
    p(id,units,value)=parameter("radial_"*id,units,value)
    function x(id,op,unit,refs...;factor=1.0)
        inputs=["x$i"=>ref for (i,ref) in enumerate(refs)]
        compute("radial_"*id,inputs,
            "out"=>benchmark_node(op,unit,"scalar",("\$x$i" for i in eachindex(refs))...;factor))
    end
    reference=p("reference_radius","m",radius)
    r=x("radius","add","m",reference,displacement)
    stretch=x("radius_ratio","divide","1",r,reference)
    x("volume_ratio","multiply","1",stretch,stretch)
    function exchange(id,from,to,power)
        process(id,"internal_exchange",[(from,-1.0,"1"),(to,1.0,"1")],["p"=>power],
            "out"=>benchmark_node("scale","W","scalar","\$p"))
    end
    function port(id,store,power,use;category="heat")
        sign=use=="input" ? 1.0 : -1.0
        process(id*"_port","external_boundary",[(store,sign,"1")],["p"=>power],
            "out"=>benchmark_node("scale","W","scalar","\$p");boundary_id=boundary(id,use;category))
    end
    measure="parameter:cell_volume"
    electron=integrate("compression_electron_energy",ue,"J")
    ion=integrate("compression_ion_energy",ui,"J")
    thermal=x("thermal_energy","add","J",electron,ion)
    if linked
        step_width=p("step","s",step_s)
        # Consistent initialization has no preceding interval. Every
        # accepted update uses the full contracted width.
        step_width=x("elapsed_step","minimum","s","time",step_width)
        dr=x("displacement_step","multiply","m","rate:liner_displacement",step_width)
        previous=x("previous_radius","subtract","m",r,dr)
        grad=x("pressure_gradient","shell_adiabatic_gradient","1/m",r,dr)
        pressure_force=x("pressure_force","multiply","N",thermal,grad)
    else
        pressure_force=x("pressure_force","scale","N",x("energy_per_radius","divide","N",thermal,r);factor=4/3)
    end
    damping=p("drag","N*s/m",drag)
    period=p("period","s",spec["period_s"])
    envelope=linked ? x("phase","shell_pulse_mean","1","time",period,step_width) :
        x("phase","shell_periodic_envelope","1","time",period)
    zero_force=p("zero_force","N",0.0)
    fdrive=x("drive_force","add","N",p("bias_force","N",spec["bias_force_N"]),
        x("pulse_force","multiply","N",envelope,p("force_amplitude","N",spec["pulse_force_N"])))
    axial_force=zero_force
    if get(spec,"frozen_axial_flux",false)
        axial_energy=field^2*sum(geometry.volumes_m3)/(2BENCHMARK_MU0)
        # Retain millijoule increments near a turning point without subtracting
        # two independently rounded multi-megajoule states in the balance.
        az=scalar_store("compressed_axial_field","energy","J",0.0;region="radial_liner",
            domain="signed",lower_bound=nextfloat(-axial_energy),scale=axial_energy)
        total=x("axial_energy","add","J",p("axial_energy_reference","J",axial_energy),az)
        energy_offsets["compressed_axial_field"]="radial_axial_energy_reference"
        endpoint=x("axial_energy_per_radius","divide","N",total,r)
        if discrete
            # U*r^2 is invariant. The secant gives exact work for both
            # compression and expansion and stays finite at a turning point.
            if !linked
                dr=x("displacement_step","multiply","m","rate:liner_displacement",p("step","s",step_s))
                previous=x("previous_radius","subtract","m",r,dr)
            end
            ratio=x("radius_step_ratio","divide","1",r,previous)
            mean_factor=x("secant_factor","add","1",ratio,x("squared_step_ratio","multiply","1",ratio,ratio))
            axial_force=x("axial_field_force","multiply","N",endpoint,mean_factor)
        else
            axial_force=x("axial_field_force","scale","N",endpoint;factor=2.0)
        end
    end
    pinch_force=zero_force
    if circuit!==nothing
        K=BENCHMARK_MU0*g["length_m"]/(2π)
        L0=Physics.coaxial_inductance(radius,circuit["return_radius_m"],K)
        I0=Float64(circuit["initial_current_A"])
        resistance=Float64(circuit["resistance_ohm"])
        isfinite(I0) && I0>0 && isfinite(resistance) && resistance>0 ||
            throw(ArgumentError("the unipolar coaxial circuit needs positive current and resistance"))
        # At the declared zero-speed iterate the commutator and winding
        # already draw current. The consistent DAE initialization solves
        # these guesses together with the actual initial liner velocity.
        recovery_R=recovery===nothing ? 0. : recovery.values["load_resistance"]
        magnetic_rate=I0*(circuit["bias_voltage_V"]-I0*(resistance+recovery_R))
        magnetic=scalar_store("coaxial_magnetic_energy","energy","J",L0*I0^2/2;region="radial_liner",
            initial_rate_guess=linked ? magnetic_rate : nothing)
        outer=p("return_radius","m",circuit["return_radius_m"])
        scale_L=p("inductance_scale","H",K)
        radial_L=x("inductance","shell_coaxial_inductance","H",r,outer,scale_L)
        I2=x("current_squared","scale","A^2",x("coenergy_per_inductance","divide","A^2",magnetic,radial_L);factor=2.0)
        squared_scale=p("current_scale_squared","A^2",I0^2)
        normalized_I2=x("normalized_current_squared","divide","1",I2,squared_scale)
        normalized_I=x("normalized_current","dimensionless_power","1",normalized_I2;factor=0.5)
        current_scale=p("current_scale","A",I0)
        endpoint_I=x("circuit_current","multiply","A",normalized_I,current_scale)
        I=endpoint_I
        if linked
            # ΔU = I_mid Δ(LI) - I_old I_new ΔL/2. The same midpoint
            # current drives supply, resistive heating and recovery.
            old_L=x("previous_inductance","shell_coaxial_inductance","H",previous,outer,scale_L)
            delta=x("magnetic_step","multiply","J","rate:coaxial_magnetic_energy",step_width)
            old_U=x("previous_magnetic_energy","subtract","J",magnetic,delta)
            old_I2=x("old_current_squared","scale","A^2",
                x("old_energy_per_inductance","divide","A^2",old_U,old_L);factor=2.)
            ratio2=x("old_normalized_squared","divide","1",old_I2,squared_scale)
            old_I=x("previous_current","multiply","A",current_scale,
                x("old_normalized","dimensionless_power","1",ratio2;factor=.5))
            I=x("mean_current","scale","A",x("current_sum","add","A",endpoint_I,old_I);factor=.5)
            I2=x("mean_current_squared","multiply","A^2",I,I)
            gradient=x("inductance_gradient","shell_coaxial_gradient","H/m",r,dr,scale_L)
            product=x("endpoint_product","multiply","A^2",old_I,endpoint_I)
            pinch_force=x("pinch_force","scale","N",x("coenergy_gradient","multiply","N",gradient,product);factor=.5)
        end
        voltage=x("drive_voltage","add","V",p("bias_voltage","V",circuit["bias_voltage_V"]),
            x("pulse_voltage","multiply","V",p("voltage_amplitude","V",circuit["pulse_voltage_V"]),envelope))
        min(circuit["bias_voltage_V"],circuit["bias_voltage_V"]+circuit["pulse_voltage_V"])>=0 ||
            throw(ArgumentError("unipolar supply declares a nonnegative voltage throughout its envelope"))
        port("pinch_circuit_supply","coaxial_magnetic_energy",x("supply_power","multiply","W",I,voltage),"input";category="electric")
        port("pinch_circuit_ohmic_rejection","coaxial_magnetic_energy",
            x("ohmic_power","multiply","W",I2,p("resistance","Ohm",resistance)),"loss")
        if recovery!==nothing
            m=recovery
            # Average the commutator duty over its fast switching timescale.
            # The measured current still determines the power in each resolved
            # pulse phase. The ordinary winding loss remains a separate debit.
            R=p("recovery_effective_resistance","Ohm",m.values["load_resistance"])
            discharge=x("recovery_magnetic_discharge","multiply","W",I2,R)
            capacitor_id=module_name(m,"capacitor_energy")
            initial_energy=m.card.stores["capacitor_inventory"]["initial_value"]
            capacitor=scalar_store(capacitor_id,"energy","J",initial_energy;region="radial_liner",domain="nonnegative",
                scale=max(1.0,m.values["capacitor_time"]*I0^2*m.values["load_resistance"]),
                initial_rate_guess=linked ? m.values["conversion_fraction"]*I0^2*recovery_R-
                    initial_energy/m.values["capacitor_time"] : nothing)
            eta=p("recovery_efficiency","1",m.values["conversion_fraction"])
            recovered=x("recovery_capacitor_charge","multiply","W",discharge,eta)
            exchange(module_name(m,"to_capacitor"),"coaxial_magnetic_energy",capacitor_id,recovered)
            heat=x("recovery_switch_heat","subtract","W",discharge,recovered)
            allocated=compute(module_name(m,"switch_heat_density"),
                ["P"=>heat,"V"=>"parameter:volume","mask"=>"parameter:uniform_utility_allocation"],
                "mean"=>benchmark_node("divide","W/m^3","scalar","\$P","\$V"),
                "out"=>benchmark_node("multiply","W/m^3","cells","mean","\$mask"))
            process(module_name(m,"switch_loss"),"integrated_exchange",
                [("plant_utility_heat",1.0,"1"),("coaxial_magnetic_energy",-1.0,"1")],
                ["p"=>allocated,"volume"=>"parameter:cell_volume"],
                "out"=>benchmark_node("scale","W/m^3","cells","\$p");
                extra=Dict("spatial_relation"=>Dict("volume_input"=>"volume")))
            relaxation=p("recovery_time","s",m.values["capacitor_time"])
            delivered=if linked
                increment=x("buffer_increment","multiply","J","rate:"*capacitor_id,step_width)
                prior=x("previous_buffer","subtract","J",capacitor,increment)
                x("recovery_bus_power","shell_buffer_discharge","W",prior,recovered,step_width,relaxation)
            else
                x("recovery_bus_power","divide","W",capacitor,relaxation)
            end
            port(module_name(m,"bus"),capacitor_id,delivered,"useful_output";category="electric")
            module_limit(m,"commutation_voltage",x("recovery_terminal_voltage","multiply","V",endpoint_I,R))
        end
        if !linked
            pinch_force=x("pinch_force","scale","N",
                x("pinch_coenergy_per_radius","divide","N",x("pinch_twice_coenergy","multiply","J",I2,p("force_inductance_scale","H",K)),r);factor=-0.5)
        end
        obs("coaxial_circuit_current",endpoint_I,"Unipolar current recovered from actual dynamic magnetic energy and inductance";unit="A")
    end
    if haskey(spec,"winding_sheet")
        linked && haskey(g,"curve_coils") ||
            throw(ArgumentError("the conducting sheet requires actual windings and discrete flux work"))
        eddy=bind_winding_sheet!(spec["winding_sheet"],g,radius,circuit,step_width,displacement,drive_speed,
            scalar_store,x,p,process,exchange,port)
        axial_force=x("sheet_and_axial_force","add","N",axial_force,eddy)
    end
    total_force=x("unbalanced_force","add","N",
        x("plasma_and_axial_force","add","N",pressure_force,axial_force),
        x("circuit_and_actuator_force","add","N",pinch_force,fdrive))
    velocity=x("speed","divide","m/s",total_force,damping)
    process("radial_liner_motion","source",[("liner_displacement",1.0,"1")],["v"=>velocity],
        "out"=>benchmark_node("scale","m/s","scalar","\$v"))
    log_volume_rate=if linked
        x("log_volume_rate","scale","1/s",x("radial_rate","multiply","1/s",velocity,grad);factor=1.5)
    else
        x("log_volume_rate","scale","1/s",x("radial_rate","divide","1/s",velocity,r);factor=2.0)
    end
    for (id,u) in (("electron",ue),("ion",ui))
        expansion_power=compute("radial_"*id*"_pdv",["u"=>u,"f"=>log_volume_rate],
            "p"=>benchmark_node("multiply","W/m^3","cells","\$u","\$f"),
            "out"=>benchmark_node("scale","W/m^3","cells","p";factor=2/3))
        process("radial_"*id*"_work_transfer","integrated_exchange",[(id*"_energy",-1.0,"1"),("liner_heat",1.0,"1")],
            ["p"=>expansion_power,"volume"=>measure],"out"=>benchmark_node("scale","W/m^3","cells","\$p");
            extra=Dict("spatial_relation"=>Dict("volume_input"=>"volume")))
    end
    # The coaxial co-energy force is (I²/2)dL/dr. Paired energy transfers
    # give VI − RI² − (I²/2)dL/dt, equivalent to the common RL flux equation.
    get(spec,"frozen_axial_flux",false) &&
        exchange("radial_axial_field_work","compressed_axial_field","liner_heat",
            x("axial_field_power","multiply","W",axial_force,velocity))
    circuit===nothing || exchange("radial_pinch_work","coaxial_magnetic_energy","liner_heat",
        x("coaxial_field_work","multiply","W",pinch_force,velocity))
    if !iszero(spec["bias_force_N"]) || !iszero(spec["pulse_force_N"])
        efficiency=Float64(spec["actuator_efficiency"])
        0<efficiency<=1 || throw(ArgumentError("radial actuator requires a positive efficiency"))
        drive_work=x("actuator_work","multiply","W",fdrive,velocity)
        draw=x("actuator_draw","scale","W",x("actuator_positive_work","maximum","W",drive_work,p("no_work","W",0.0));factor=inv(efficiency))
        rejection=x("actuator_heat_rejection","subtract","W",draw,drive_work)
        port("radial_actuator_supply","liner_heat",draw,"input";category="electric")
        port("radial_actuator_rejection","liner_heat",rejection,"loss")
    end
    speed_square=x("speed_square","multiply","m^2/s^2",velocity,velocity)
    port("radial_liner_dissipation","liner_heat",x("liner_drag_power","multiply","W",speed_square,damping),"loss")
    obs("compression_radius",r,"Evolved radius of the overdamped homologous liner";unit="m")
    obs("compression_speed",velocity,"Shared material pressure, magnetic co-energy and actuator force balance";unit="m/s")
    nothing
end
