import Serialization

# Keep the original clock and all startup debits. The checkpoint is only
# trusted if it matches the independently integrated prefix, byte for byte.
function preheat_boundary(task)
    task===nothing && return nothing
    n=FusionConceptStage01.Accounting.first_observed_cycle(task)-1
    iszero(n) && return nothing
    edges=task["phase_edges_s"]
    n*last(edges)
end

function reactor_checkpoint_directory(f,dir;on_checkpoint=get(task_local_storage(),:reactor_checkpoint_event,nothing))
    isdir(dir) || throw(ArgumentError("missing reactor checkpoint directory"))
    task_local_storage(:reactor_checkpoint_event,on_checkpoint) do
        task_local_storage(f,:reactor_checkpoint_directory,abspath(dir))
    end
end

function restore_preheat(component,time,dt,state)
    io=IOBuffer()
    Serialization.serialize(io,(;component,time,dt,state))
    bytes=take!(io)
    sha=bytes2hex(sha256(bytes))
    dir=get(task_local_storage(),:reactor_checkpoint_directory,nothing)
    existing=false
    if dir!==nothing
        path=joinpath(dir,component*"-"*sha*".jls")
        existing=isfile(path)
        if !existing
            temp,out=mktemp(dir)
            try
                write(out,bytes)
            finally
                close(out)
            end
            # Only expose a completed payload under its content address.
            mv(temp,path)
        end
        notify=get(task_local_storage(),:reactor_checkpoint_event,nothing)
        notify===nothing || notify((;component,time,dt,sha,existing))
        persisted=read(path)
        persisted==bytes || throw(ArgumentError("changed $component preheat checkpoint"))
        bytes=persisted
    end
    saved=Serialization.deserialize(IOBuffer(bytes))
    receipt=Dict{String,Any}("component"=>component,"time_s"=>time,"step_s"=>dt,
        "sha256"=>sha,"bytes"=>length(bytes),"persisted"=>dir!==nothing,"read_existing"=>existing)
    scope=live_preheat_scope()
    scope===nothing || (scope.originals[component]=copy(receipt))
    # A fresh run continues on the original state. After interruption,
    # advance the persisted state and retain the live prefix as a one-step control.
    saved.state,receipt
end

function preheat_overlap!(receipt,continuous,resumed)
    isequal(continuous,resumed) || throw(ArgumentError("discontinuous preheat overlap for "*receipt["component"]))
    receipt["overlap_end_s"]=receipt["time_s"]+receipt["step_s"]
    receipt["overlap_max_absolute_difference"]=0.
    scope=live_preheat_scope()
    if scope!==nothing
        name=receipt["component"]
        original=scope.originals[name]
        all(isequal(receipt[k],v) for (k,v) in original) || throw(ArgumentError("changed preheat overlap"))
        scope.originals[name]=copy(receipt)
    end
end

function check_moving_electric_meter(boundaries,electric)
    meters=electric["meters"]
    aux,out=meters["auxiliary"],meters["electric_output"]
    isempty(intersect(keys(aux),keys(out))) || throw(ArgumentError("reused electrical boundary"))
    same(a,b)=isfinite(a) && isfinite(b) && isapprox(a,b;rtol=1e-10,atol=0.)
    for (group,key) in ((aux,"energy_input_J"),(out,"energy_output_J"))
        for (id,J) in group
            row=get(boundaries,id,nothing)
            row!==nothing && row["domain"]=="electric" && J>=0 && same(J,row[key]) ||
                throw(ArgumentError("unmatched moving electrical boundary $id"))
        end
    end
    for (id,row) in boundaries
        get(row,"domain","")=="electric" || continue
        same(get(aux,id,0.),row["energy_input_J"]) && same(get(out,id,0.),row["energy_output_J"]) ||
            throw(ArgumentError("missing moving electrical meter $id"))
    end
    load=sum(values(aux);init=0.)
    draw=electric["wall_plug_draw_J"]+load
    gross=sum(values(out);init=0.)+(electric["recoverable_thermal_J"]-electric["thermal_conversion_loss_J"])
    same(electric["auxiliary_draw_J"],load) && same(electric["recirculating_input_J"],draw) &&
        same(electric["gross_electric_output_J"],gross) &&
        same(electric["net_electric_output_J"],electric["gross_electric_output_J"]-electric["recirculating_input_J"]) ||
        throw(ArgumentError("moving supply or recovery not counted once at the grid"))
    meters
end

function winding_sheet_meter(rows,config,account,n,mmax,angles,order;
        initial_sheet_ohm,initial_currents_A)
    F=FusionConceptStage01
    g=config["geometry"]
    g["metric"]=="cylindrical" || throw(ArgumentError("moving sheet requires cylindrical geometry"))
    length_m=g["length_m"]
    coils=F.shell_curve_coils(g)
    circuit=config["radial_dynamics"]["coaxial_circuit"]
    R=initial_sheet_ohm*length_m/(2π*first(rows).a.radius_m)
    R<=circuit["resistance_ohm"]*(1+eps()*4) ||
        throw(ArgumentError("axial sheet exceeds total measured series resistance"))
    electric=account["energy"]["finite_electric"]
    electric["metering"]=="plant_conversions" || throw(ArgumentError("missing plant meters"))
    meters=check_moving_electric_meter(account["boundaries"],electric)
    recovery=get(F.shell_module_bindings(config),"pulsed_magnetic_energy",nothing)
    bus=recovery===nothing ? 0. : meters["electric_output"][F.module_name(recovery,"bus")]
    draw=meters["auxiliary"]["pinch_circuit_supply"]
    isapprox(sum(x.supply_J for x in rows),draw;rtol=1e-10) &&
        isapprox(sum(x.recovery_bus_J for x in rows),bus;rtol=1e-10) &&
        isapprox(sum(x.joule_J for x in rows),account["boundaries"]["pinch_circuit_ohmic_rejection"]["energy_output_J"];rtol=1e-10) ||
        throw(ArgumentError("moving sheet electrical history differs from grid"))
    last_state=first(rows).a
    for r in rows
        r.a==last_state || throw(ArgumentError("sheet state discontinuity"))
        last_state=r.b
        meter=moving_absorber_step(r.a,r.b,r.x,circuit,F.BENCHMARK_MU0*length_m/(2π),length_m,r.end_s-r.start_s)
        all(k in (:residuals,:worst) || isapprox(getproperty(meter,k),getproperty(r,k);rtol=1e-10)
            for k in keys(meter)) || throw(ArgumentError("sheet ports differ from motion"))
    end
    response=cylindrical_sheet_history(rows,coils,length_m,n,mmax,angles,order;
        initial_sheet_ohm,initial_currents_A)
    records=map(rows,response.samples) do r,x
        initial_work=r.plasma_pdv_J+r.axial_work_J+r.actuator_J+r.magnetic_work_J-r.drag_J
        modes=[merge(t,(;current_A=vec(t.current_A),emf_V=vec(t.emf_V))) for t in x.modes]
        merge(x,(;modes,axial_joule_J=r.joule_J,uncompensated_mechanical_J=initial_work+x.mechanical_J,
            r.switch_heat_J,r.capacitor_change_J,r.supply_J,r.recovery_bus_J))
    end
    merge(response,(;samples=records,initial_currents_A=vec.(initial_currents_A),
        final_currents_A=vec.(response.final_currents_A),mode_layout="axial index varies first, cosine then sine",
        coil_geometry=F.winding_geometry_identity(F.canonical_winding.(coils)),
        grid_net_J=electric["net_electric_output_J"],pinch_grid_draw_J=draw-bus,
        missing_feedback="eddy force not returned to motion, winding work unmetered, unresolved wall heat and plasma coupling"))
end

function winding_absorber_meter(rows,config,account;orders=(4,8))
    F=FusionConceptStage01
    geometry=config["geometry"]
    geometry["metric"]=="cylindrical" || throw(ArgumentError("coaxial winding comparison requires a cylinder"))
    circuit=config["radial_dynamics"]["coaxial_circuit"]
    length_m=geometry["length_m"]
    coils=F.shell_curve_coils(geometry)
    electric=account["energy"]["finite_electric"]
    electric["metering"]=="plant_conversions" || throw(ArgumentError("missing plant conversion meters"))
    meters=check_moving_electric_meter(account["boundaries"],electric)
    function require_meter(actual,expected)
        isapprox(actual,expected;rtol=1e-10,atol=0.) ||
            throw(ArgumentError("winding history and measured ports differ"))
    end
    recovery=get(F.shell_module_bindings(config),"pulsed_magnetic_energy",nothing)
    draw=meters["auxiliary"]["pinch_circuit_supply"]
    bus=recovery===nothing ? 0. : meters["electric_output"][F.module_name(recovery,"bus")]
    require_meter(sum(r.supply_J for r in rows),draw)
    require_meter(sum(r.recovery_bus_J for r in rows),bus)
    require_meter(sum(r.joule_J for r in rows),account["boundaries"]["pinch_circuit_ohmic_rejection"]["energy_output_J"])
    for r in rows
        step=moving_absorber_step(r.a,r.b,r.x,circuit,F.BENCHMARK_MU0*length_m/(2π),length_m,r.end_s-r.start_s)
        for k in keys(step)
            k in (:residuals,:worst) || require_meter(getproperty(r,k),getproperty(step,k))
        end
    end
    histories=[winding_absorber_history(rows,coils,length_m,circuit;order=n) for n in orders]
    (;histories,grid_net_J=electric["net_electric_output_J"],coil_geometry=F.winding_geometry_identity(F.canonical_winding.(coils)),
        pinch_grid_draw_J=draw-bus,
        missing_feedback="winding terminal, plasma response and local material stress not evolved in the coaxial circuit")
end

# Recover Faraday, Lorentz and winding terminal work from the committed
# current endpoints. Stored energy includes the signed mutual change
# relative to the fixed winding field at startup.
# Integrated jump across the conducting surface. Positive is into
# the material. In the sheet frame E'·K is Joule heating. In the lab
# E=E'-v×B on each side and n×[B]=mu0 K, so the inward jump is
# Q+2v·(K×Bavg). Moving the surface subtracts v·(K×Bavg) once.
# Use the accepted modal currents, without solving a second trajectory.
function winding_surface_history(rows,modes,config)
    F=FusionConceptStage01
    g=config["geometry"]
    spec=config["radial_dynamics"]["winding_sheet"]
    n=spec["axial_cells"];max_m=spec["max_harmonic"]
    angles=spec["angular_cells"];order=spec["order"]
    length_m=g["length_m"]
    coils=F.shell_curve_coils(g)
    r0=first(rows).a.radius_m
    function currents(x)
        length(x)==length(modes) || throw(DimensionMismatch("incomplete surface current"))
        values=[zeros(m==0 ? n : n-1,m==0 ? 1 : 2) for m=0:max_m]
        for (amp,mode) in zip(x,modes)
            view(values[mode.m+1],:,mode.j).+=amp.*mode.u
        end
        values
    end
    drive0=F.cylindrical_sheet_drive(coils,r0,length_m,n,max_m,angles,order)
    blocks0=[F.cylindrical_sheet_block(r0,length_m,n,m,max(order,2m+4)) for m=0:max_m]
    max_rel_dL=0.
    max_rel_dR=0.
    max_rel_psi=0.
    history=map(rows) do row
        dt=row.end_s-row.start_s
        radius=(row.a.radius_m+row.b.radius_m)/2
        dr=row.b.offset_m-row.a.offset_m
        dr_from_0=radius-r0
        mean=currents((row.a.eddy_A+row.b.eddy_A)/2)
        drive=F.cylindrical_sheet_drive(coils,radius,length_m,n,max_m,angles,order)
        harmonics=map(0:max_m) do m
            I=mean[m+1]
            q=max(order,2m+4)
            block=F.cylindrical_sheet_block(radius,length_m,n,m,q)
            b0=blocks0[m+1]
            max_rel_dL=max(max_rel_dL,norm(block.L-b0.L)/max(norm(b0.L),floatmin(Float64)))
            max_rel_dR=max(max_rel_dR,norm((radius/r0)*block.R-b0.R)/max(norm(b0.R),floatmin(Float64)))
            lin_psi=drive0[m+1].psi.+dr_from_0.*drive0[m+1].slope
            psi_scale=max(norm(drive0[m+1].psi),norm(drive0[1].psi),floatmin(Float64))
            max_rel_psi=max(max_rel_psi,norm(drive[m+1].psi-lin_psi)/psi_scale)
            # Maxwell stress of the induced field, evaluated by virtual
            # work on the symmetric Green integral, including both faces.
            derivative=F.cylindrical_sheet_block(radius,length_m,n,m,q;radial_derivative=true)
            self=dot(I,derivative*I)/2
            imposed=dot(I,drive[m+1].slope)
            heat=dt*spec["sheet_ohm"]*(radius/r0)*dot(I,block.R*I)
            work=dr*(self+imposed)
            all(isfinite,(self,imposed,heat,work)) && heat>=0 ||
                throw(DomainError(m,"invalid integrated magnetic stress"))
            (;harmonic=m,self_force_N=self,external_force_N=imposed,heat_J=heat,
                work_J=work,lab_in_J=heat+2work,swept_J=work,material_in_J=heat+work)
        end
        total(k)=sum(getproperty(v,k) for v in harmonics)
        heat=total(:heat_J);work=total(:work_J)
        # The independent axial circuit is orthogonal to the eddy modes.
        # The zero harmonic of the stream function carries no axial current.
        axial=row.magnetic_work_J
        lab=total(:lab_in_J)+row.joule_J+2axial
        swept=total(:swept_J)+axial
        relative=total(:material_in_J)+row.joule_J+axial
        (;row.start_s,row.end_s,harmonics,lab_in_J=lab,swept_J=swept,material_in_J=relative,
            heat_J=heat,work_J=work,geometry_heat_difference_J=heat-row.sheet.heat_J,
            geometry_work_difference_J=work-row.sheet.mechanical_J,
            sheet_field_residual_J=row.sheet.field_change_J+heat+work-row.sheet.terminal_J)
    end
    absolute(k)=sum(abs(getproperty(x,k)) for x in history)
    max_stored=maximum(r.sheet.stored_J for r in rows)
    total_heat=sum(abs(r.sheet.heat_J) for r in rows)
    total_term=sum(abs(r.sheet.terminal_J) for r in rows)
    nonlin_bound_J=max_rel_dL*max_stored+max_rel_dR*total_heat+max_rel_psi*total_term
    nonlinearity=(;max_rel_dL,max_rel_dR,max_rel_psi_nonlin=max_rel_psi,nonlinearity_energy_bound_J=nonlin_bound_J)
    (;history,absolute_geometry_heat_difference_J=absolute(:geometry_heat_difference_J),
        absolute_geometry_work_difference_J=absolute(:geometry_work_difference_J),
        absolute_field_residual_J=absolute(:sheet_field_residual_J),
        moving_mesh_nonlinearity=nonlinearity,
        scope="Axial and winding sheet surface jump using accepted currents at midpoint geometry, with moving-mesh nonlinearity bound. Does not add a second grid load.")
end

function winding_mode_balance(modes,a,b,dt,x,r0)
    i=a.eddy_A;j=b.eddy_A
    length(i)==length(j)==length(modes) || throw(ArgumentError("truncated eddy currents"))
    h=(i.+j)./2
    di=j.-i
    dr=b.offset_m-a.offset_m
    L=getproperty.(modes,:L);R=getproperty.(modes,:R)
    beta=getproperty.(modes,:slope)
    psi=getproperty.(modes,:linkage)
    flux=L.*di.+dt.*R.*h.+dr.*beta
    scale=norm(L.*i)+norm(L.*j)+dt*norm(R.*h)+abs(dr)*norm(beta)
    force=dot(h,beta)
    heat=dt*dot(h,R.*h)
    stored=dot(j,L.*j)/2
    change=dot(h,L.*di)
    cross=dot(di,psi.+a.offset_m.*beta)+dr*dot(j,beta)
    work=force*dr
    terminal=dt*x.sheet_terminal_W
    draw=dt*x.sheet_draw_W
    dump=dt*x.sheet_dump_W
    all(v->isfinite(v)&&v>=0,(heat,draw,dump,stored)) || throw(ArgumentError("invalid sheet power"))
    field=b.sheet_field_J-a.sheet_field_J
    small=max(norm(L.*j)*norm(j),norm(L.*i)*norm(i),abs(heat),abs(work),floatmin(Float64))
    big=max(abs(a.sheet_field_J),abs(b.sheet_field_J),abs(cross),abs(draw),abs(dump),small)
    errors=(;faraday=norm(flux)/max(scale,floatmin(Float64)),mechanical=abs(work-dt*x.sheet_work_W)/small,
        ohmic=abs(heat-dt*x.sheet_heat_W)/small,energy=abs(change+heat+work)/small,
        mutual=abs(cross-terminal)/big,terminal=abs(draw-dump-terminal)/big,
        storage=abs(field-change-cross)/big)
    (;heat_J=heat,force_N=force,draw_J=draw,dump_J=dump,terminal_J=terminal,
        stored_J=stored,change_J=change,mechanical_J=work,cross_J=cross,
        field_change_J=field,errors,worst=maximum(values(errors)))
end

"""Continuous passive-converter support on one measured motion history.

At fixed load resistance the switch partitions a known I²R loss. A unit
injected uniformly during interval i leaves a fraction k_i in the buffer
at the end. Both k_i and 1-k_i are nonnegative. Thus no interior choice
of duty-dependent switch yield can beat ideal charge at every step.
Supply losses are sinks. Only the positive part of each terminal step
can draw power, and neither negative work nor buffer stock is a sale.
"""
function moving_conversion_support(rows,electric,bus)
    initial=first(rows).a.capacitor_J
    remaining=1.
    terms=NamedTuple[]
    endpoint=last(rows).b
    stop=last(rows).end_s
    for r in Iterators.reverse(rows)
        r.end_s==stop && r.b==endpoint || throw(ArgumentError("discontinuous conversion history"))
        endpoint=r.a
        stop=r.start_s
        dt=r.end_s-r.start_s
        load=dt*r.x.recovery_ohm*((r.a.current_A+r.b.current_A)/2)^2
        tau=get(r.x,:buffer_time_s,nothing)
        z=tau===nothing ? 0. : dt/tau
        tau===nothing && (!iszero(load) || !iszero(initial)) &&
            throw(ArgumentError("unresolved recovery time"))
        dt>0 && isfinite(z) && z>=0 && 0<=r.switch_heat_J<=load ||
            throw(ArgumentError("invalid passive switch history"))
        held=remaining*(iszero(z) ? 1. : -expm1(-z)/z)
        # For any nonnegative charge distribution of the same total,
        # the exponential retention kernel is increasing in injection time.
        # The two endpoint impulses give sharp support without a slew limit.
        held_early=remaining*exp(-z)
        held_late=remaining
        0<=held_early<=held_late<=1 && held_early-4eps()<=held<=held_late+4eps() ||
            throw(ArgumentError("invalid storage weight"))
        accepted=load-r.switch_heat_J
        terminal=hasproperty(r,:sheet) ? r.sheet.terminal_J : 0.
        push!(terms,(;r.start_s,r.end_s,inverse_time_s=z/dt,load_J=load,accepted_J=accepted,held,held_early,held_late,
            positive_winding_J=max(0.,terminal),positive_actuator_J=max(0.,r.actuator_J)))
        remaining*=exp(-z)
    end
    reverse!(terms)
    initial_bus=initial*(1-remaining)
    output(k)=initial_bus+sum(getproperty(r,k)*(1-r.held) for r in terms)
    stored(k)=initial*remaining+sum(getproperty(r,k)*r.held for r in terms)
    reference=output(:accepted_J)
    peak=output(:load_J)
    energy=initial+sum(r.load_J for r in terms)
    tol=1e-10*max(energy,floatmin(Float64))
    abs(reference-bus)<=tol && abs(stored(:accepted_J)-last(rows).b.capacitor_J)<=tol &&
        abs(peak+stored(:load_J)-energy)<=tol ||
        throw(ArgumentError("switch and storage integrals differ from actual ports"))
    aux=electric["meters"]["auxiliary"]
    actuator=sum(r.positive_actuator_J for r in terms)
    winding=sum(r.positive_winding_J for r in terms)
    purchased=get(aux,"sheet_winding_supply",0.)+get(aux,"radial_actuator_supply",0.)
    debit=actuator+winding
    debit<=purchased*(1+1e-10) || throw(ArgumentError("supply would require active gain"))
    net=electric["net_electric_output_J"]
    # This is conditional on the measured trajectory and other meters.
    # If efficiency can tend to zero, a strictly positive terminal load
    # has no finite purchase upper bound and hence no finite net floor.
    ceiling=net+(peak-bus)+(purchased-debit)
    earliest=initial_bus+sum(r.load_J*(1-r.held_early) for r in terms)
    latest=initial_bus+sum(r.load_J*(1-r.held_late) for r in terms)
    early_stock=initial*remaining+sum(r.load_J*r.held_early for r in terms)
    late_stock=initial*remaining+sum(r.load_J*r.held_late for r in terms)
    latest-tol<=peak<=earliest+tol && abs(early_stock+earliest-energy)<=tol &&
        abs(late_stock+latest-energy)<=tol || throw(ArgumentError("switch waveform enclosure failed"))
    # A power extremum and an energy extremum have different timing.
    # Maximize the entering stock by charging all earlier steps late;
    # combine this with the entire current load just at its left endpoint.
    entering=initial
    peak_W=0.
    peak_step_W=0.
    for r in terms
        dt=r.end_s-r.start_s
        z=r.inverse_time_s*dt
        available=entering+r.load_J
        peak_W=max(peak_W,available*r.inverse_time_s)
        peak_step_W=max(peak_step_W,available*(-expm1(-z))/dt)
        entering=entering*exp(-z)+r.load_J
    end
    abs(entering-late_stock)<=tol || throw(ArgumentError("terminal buffer support mismatch"))
    arbitrary=(;maximum_bus_J=earliest,corresponding_terminal_buffer_J=early_stock,
        maximum_instantaneous_bus_W=peak_W,maximum_step_mean_bus_W=peak_step_W,
        conditional_net_lower_J="unbounded_below",
        lower_scope="Passive non-regenerative drives with unresolved within-step reversals and no positive efficiency floor",
        latest_ideal_charge_bus_J=latest,latest_ideal_terminal_buffer_J=late_stock,
        conditional_net_upper_J=ceiling+(earliest-peak),
        scope="Any nonnegative charge waveform per interval at fixed switch load integral. No extra energy at cuts.")
    # A zero signed step integral does not exclude positive work on
    # substeps. Do not derive a finite floor from cancellation.
    floor=iszero(debit) ? "unresolved_positive_substep_work" : "unbounded_below"
    (;terms,arbitrary_charge_timing=arbitrary,initial_buffer_J=initial,initial_release_J=initial_bus,
        measured_bus_J=bus,maximum_bus_J=peak,corresponding_terminal_buffer_J=stored(:load_J),
        minimum_actuator_draw_J=actuator,minimum_winding_draw_J=winding,
        measured_combined_draw_J=purchased,measured_net_J=net,conditional_net_upper_J=ceiling,
        conditional_net_lower_J=floor,
        scope="Uniform charging within each step. Fixed motion, sheet impedance, load, buffer time and other plant meters. Passive charge in [0,1], non-regenerative drives in (0,1], no reset or calibration inference.")
end

# Directed binary64 arithmetic for a conditional, continuous-time comparison.
# No global rounding-mode changes: field solves can be threaded.
struct SheetInterval
    lo::Float64
    hi::Float64
    function SheetInterval(a::Float64,b::Float64=a)
        isfinite(a) && isfinite(b) && a<=b || throw(DomainError((a,b),"invalid sheet interval"))
        new(a,b)
    end
end
Base.:+(a::SheetInterval,b::SheetInterval)=SheetInterval(prevfloat(a.lo+b.lo),nextfloat(a.hi+b.hi))
Base.:-(a::SheetInterval,b::SheetInterval)=SheetInterval(prevfloat(a.lo-b.hi),nextfloat(a.hi-b.lo))
function Base.:*(a::SheetInterval,b::SheetInterval)
    x,y=extrema((a.lo*b.lo,a.hi*b.lo,a.lo*b.hi,a.hi*b.hi))
    SheetInterval(prevfloat(x),nextfloat(y))
end
function Base.:/(a::SheetInterval,b::SheetInterval)
    b.lo>0 || throw(DomainError(b,"nonpositive sheet scale"))
    a*SheetInterval(prevfloat(1/b.hi),nextfloat(1/b.lo))
end
sheet_hull(a,b)=SheetInterval(min(a.lo,b.lo),max(a.hi,b.hi))
sheet_positive(a)=SheetInterval(max(a.lo,0.),max(a.hi,0.))
sheet_pair(a)=(a.lo,a.hi)

# For 0 <= x <= 1/2 the odd/even Taylor sums bracket exp(-x).
# Divide by powers of two exactly and square with outward rounding.
function sheet_decay(x::Float64)
    x>=0 && isfinite(x) || throw(DomainError(x,"invalid RL exponent"))
    S=SheetInterval
    n=0
    while x>.5
        n+=1
        x*=.5
    end
    one=S(1.)
    function horner(k)
        y=one
        for i in k:-1:1
            y=one-S(x)*y/S(Float64(i))
        end
        y
    end
    e=S(horner(17).lo,horner(16).hi)
    for _ in 1:n
        e=sheet_positive(e*e)
    end
    S(e.lo,min(e.hi,1.))
end
sheet_decay(q::SheetInterval)=SheetInterval(sheet_decay(q.hi).lo,sheet_decay(max(q.lo,0.)).hi)

# For a saved affine displacement, L I' + R I = -g v. Carry each
# exponential solution across steps without reinitializing at the
# numerical endpoint. Terminal power is the derivative of (lambda+gx)I.
function sheet_affine_step(modes,initial,row,efficiency;depth=12)
    S=SheetInterval
    dt=S(row.end_s)-S(row.start_s)
    x0=S(row.a.offset_m)
    dx=S(row.b.offset_m)-x0
    v=dx/dt
    terms=map(modes,initial) do m,i
        L,R,g,flux=S(m.L),S(m.R),S(m.slope),S(m.linkage)
        k=R/L
        h=g*v
        steady=(S(0.)-h)/R
        (;L,g,k,h,steady,i,d0=(S(0.)-R*i-h)/L,flux)
    end
    function sample(f)
        elapsed=dt*S(f)
        offset=x0+dx*S(f)
        power=field=self=mechanical=S(0.)
        currents=SheetInterval[]
        derivatives=SheetInterval[]
        for a in terms
            e=iszero(f) ? S(1.) : sheet_decay(a.k*elapsed)
            current=iszero(f) ? a.i : e*a.i+(S(1.)-e)*a.steady
            rate=a.d0*e
            psi=a.flux+a.g*offset
            power+=a.h*current+psi*rate
            field+=psi*current
            self+=a.L*current*current*S(.5)
            mechanical+=a.h*(a.steady*elapsed+(a.i-a.steady)*((S(1.)-e)/a.k))
            push!(currents,current)
            push!(derivatives,rate)
        end
        (;f,offset,power,field,self,mechanical,currents,derivatives)
    end
    function integrate(l,r,n)
        slope=S(0.)
        offset=sheet_hull(l.offset,r.offset)
        for (a,x,y) in zip(terms,l.derivatives,r.derivatives)
            slope+=(S(2.)*a.h-a.k*(a.flux+a.g*offset))*sheet_hull(x,y)
        end
        width=dt*S(r.f-l.f)
        monotone=slope.lo>=0 || slope.hi<=0
        range=monotone ? sheet_hull(l.power,r.power) : l.power+S(0.,width.hi)*slope
        mixed=range.lo<0<range.hi
        if n>0 && (mixed || !monotone) && range.hi-range.lo>128eps(max(abs(range.lo),abs(range.hi),1.))
            m=sample((l.f+r.f)/2)
            left=integrate(l,m,n-1)
            right=integrate(m,r,n-1)
            return (;positive=left.positive+right.positive,
                peak=S(min(left.peak.lo,right.peak.lo),max(left.peak.hi,right.peak.hi)),
                witnessed_min=min(left.witnessed_min,right.witnessed_min),
                witnessed_max=max(left.witnessed_max,right.witnessed_max))
        end
        work=r.field-l.field
        positive=if range.hi<=0
            S(0.)
        elseif !mixed
            sheet_positive(work)
        else
            S(max(0.,work.lo),max(0.,(width*sheet_positive(range)).hi))
        end
        (;positive,peak=range,witnessed_min=min(l.power.hi,r.power.hi),witnessed_max=max(l.power.lo,r.power.lo))
    end
    l,r=sample(0.),sample(1.)
    q=integrate(l,r,depth)
    draw=q.peak.hi<=0 || q.positive.hi==0 ? S(0.) : sheet_positive(q.positive/S(efficiency))
    terminal=r.field-l.field
    dump=efficiency==1 && q.peak.lo>=0 ? S(0.) : sheet_positive(draw-terminal)
    stored=r.self-l.self
    heat=S(0.)-stored-r.mechanical
    heat.hi>=0 || throw(ArgumentError("negative sheet dissipation"))
    (;final=r.currents,terminal,draw,dump,heat=sheet_positive(heat),
        mechanical=r.mechanical,stored,minimum=S(q.peak.lo,q.witnessed_min),maximum=S(q.witnessed_max,q.peak.hi))
end

function sheet_affine_meter(modes,rows,efficiency)
    S=SheetInterval
    !isempty(modes) && !isempty(rows) && 0<efficiency<=1 &&
        all(a->a.L>0 && a.R>0,modes) || throw(ArgumentError("missing passive sheet data"))
    start=first(rows)
    currents=S.(start.a.eddy_A)
    length(currents)==length(modes) || throw(DimensionMismatch("initial sheet currents"))
    time=start.start_s
    offset=start.a.offset_m
    energies=(:terminal,:draw,:dump,:heat,:mechanical,:stored)
    totals=Dict(k=>S(0.) for k in energies)
    history=map(rows) do row
        time==row.start_s && offset==row.a.offset_m && row.end_s>time ||
            throw(ArgumentError("discontinuous sheet position or time"))
        q=sheet_affine_step(modes,currents,row,Float64(efficiency))
        currents=q.final
        time=row.end_s
        offset=row.b.offset_m
        for k in energies
            value=getproperty(q,k)
            previous=totals[k]
            cumulative=previous.lo==previous.hi==0 ? value :
                value.lo==value.hi==0 ? previous : previous+value
            totals[k]=k in (:draw,:dump,:heat) ? sheet_positive(cumulative) : cumulative
        end
        (;row.start_s,row.end_s,minimum_W=sheet_pair(q.minimum),maximum_W=sheet_pair(q.maximum),
            draw_J=sheet_pair(q.draw),dump_J=sheet_pair(q.dump),terminal_J=sheet_pair(q.terminal),
            mechanical_J=sheet_pair(q.mechanical),heat_J=sheet_pair(q.heat),stored_change_J=sheet_pair(q.stored))
    end
    (;minimum_W=ntuple(i->minimum(r.minimum_W[i] for r in history),2),
        maximum_W=ntuple(i->maximum(r.maximum_W[i] for r in history),2),
        energy_J=Dict(string(k)=>sheet_pair(totals[k]) for k in energies),
        final_A=sheet_pair.(currents),history,
        scope="Continuous RL response for the measured piecewise linear displacement and fixed modal data. Peaks include both one-sided limits. Excludes errors in motion, spatial truncation and switches.")
end

# Initial right limit from the installed massless liner force balance.
# At t=0 the sine-squared pulse vanishes. No step-mean velocity is used.
# These are instantaneous powers. Do not add them to integrated energies.
function sheet_initial_power(modes,state,spec,K,thermal)
    S=SheetInterval
    r=S(state.radius_m)
    drag=S(spec["drag_N_s_m"])
    eta=S(spec["winding_sheet"]["supply_efficiency"])
    !isempty(modes) && length(modes)==length(state.eddy_A) && 0<eta.lo<=1 &&
        drag.lo>0 && r.lo>0 && all(m->m.L>0 && m.R>0,modes) ||
        throw(ArgumentError("invalid initial winding conditions"))
    pressure=S(4.)*thermal/(S(3.)*r)
    pinch=(S(0.)-S(.5)*S(K)*S(state.current_A)*S(state.current_A))/r
    axial=S(2.)*S(state.axial_J)/r
    eddy=terminal=heat=S(0.)
    for (m,i) in zip(modes,state.eddy_A)
        eddy+=S(m.slope)*S(i)
    end
    v=(pressure+pinch+axial+eddy+S(spec["bias_force_N"]))/drag
    for (m,i) in zip(modes,state.eddy_A)
        rate=(S(0.)-S(m.R)*S(i)-S(m.slope)*v)/S(m.L)
        terminal+=(S(m.linkage)+S(m.slope)*S(state.offset_m))*rate+S(m.slope)*v*S(i)
        heat+=S(m.R)*S(i)*S(i)
    end
    draw=terminal.hi<=0 ? S(0.) : sheet_positive(terminal/eta)
    dump=terminal.lo>=0 && eta.lo==1 ? S(0.) : sheet_positive(draw-terminal)
    (;speed_m_s=sheet_pair(v),terminal_W=sheet_pair(terminal),draw_W=sheet_pair(draw),dump_W=sheet_pair(dump),
        mechanical_W=sheet_pair(eddy*v),heat_W=sheet_pair(sheet_positive(heat)),
        pressure_force_N=sheet_pair(pressure),pinch_force_N=sheet_pair(pinch),
        scope="Initial right limit at t=0 for the installed discrete spatial model. Excludes initial-state and spatial errors.")
end

function switch_supply_bounds(sheet,support,incoming,mesh_error)
    F=FusionConceptStage01
    se=get(sheet,"supply_efficiency_error",nothing)
    swe=get(sheet,"switch_efficiency_error",nothing)
    eta=sheet["supply_efficiency"]
    if !(F.card_number(se) && F.card_number(swe) && 0<=se<eta<=1 && 0<=swe<=1)
        return (;status="uncalibrated",reason="missing or invalid absolute efficiency intervals")
    end
    eta_lo=eta-se; eta_hi=min(1.,eta+se)
    draw_lower=incoming*eta/eta_hi
    draw_upper=incoming*eta/eta_lo
    # A charge born in this step can remain in the capacitor beyond the
    # window. Vary the accepted switch load, not the later bus release.
    bus_lo=bus_hi=support.initial_release_J
    heat_lo=heat_hi=0.
    for r in support.terms
        lo=max(0.,r.accepted_J-swe*r.load_J)
        hi=min(r.load_J,r.accepted_J+swe*r.load_J)
        bus_lo+=lo*(1-r.held_late)
        bus_hi+=hi*(1-r.held_early)
        heat_lo+=r.load_J-hi
        heat_hi+=r.load_J-lo
    end
    bus=support.measured_bus_J
    net=support.measured_net_J
    bus_lo=min(bus_lo,bus); bus_hi=max(bus_hi,bus)
    (;status="bounded",experimental_calibration_status="unverified",
        scope="Conditional on measured discrete motion and fixed impedances; two-sided absolute efficiency errors intersected with [0,1], arbitrary intrastep charging. Excludes time and spatial discretization errors.",
        supply_efficiency_error=se,switch_efficiency_error=swe,supply_efficiency_range=(eta_lo,eta_hi),
        draw_lower_J=draw_lower,draw_upper_J=draw_upper,switch_loss_lower_J=heat_lo,switch_loss_upper_J=heat_hi,
        bus_lower_J=bus_lo,bus_upper_J=bus_hi,
        grid_net_lower_J=net-(draw_upper-incoming)-(bus-bus_lo)-mesh_error,
        grid_net_upper_J=net+(incoming-draw_lower)+(bus_hi-bus)+mesh_error)
end

function reactor_absorber_history(model,plan,start,trajectory,account)
    F=FusionConceptStage01
    config=model.config
    spec=config["radial_dynamics"]
    circuit=spec["coaxial_circuit"]
    sheet=get(spec,"winding_sheet",nothing)
    r0=config["geometry"]["radius_m"]
    modes=sheet===nothing ? nothing : F.shell_sheet_modes(config["geometry"],r0,circuit,sheet)
    recovery=get(F.shell_module_bindings(config),"pulsed_magnetic_energy",nothing)
    volumes=model.geometry.volumes_m3
    length_m=config["geometry"]["length_m"]
    K=F.BENCHMARK_MU0*length_m/(2π)
    val(y,id)=y.operator_traces["semantic_computed_radial_"*id]["out"]
    store(y,id)=only(y.y[plan.state_blocks_by_id["semantic_state_"*id].value_range])
    function state(y)
        cap=recovery===nothing ? 0. : store(y,F.module_name(recovery,"capacitor_energy"))
        axial=get(spec,"frozen_axial_flux",false) ? val(y,"axial_energy") : 0.
        extra=if modes===nothing
            (;)
        else
            flux=[store(y,"sheet_"*string(i)*"_flux") for i in eachindex(modes)]
            u=store(y,"liner_displacement")
            (;eddy_A=[(flux[i]-m.slope*u)/m.L for (i,m) in pairs(modes)],flux_Wb=flux,offset_m=u,
                sheet_field_J=store(y,"sheet_field_change"))
        end
        (;extra...,radius_m=val(y,"radius"),current_A=val(y,"circuit_current"),
            magnetic_J=store(y,"coaxial_magnetic_energy"),capacitor_J=cap,axial_J=axial)
    end
    before=start
    rows=NamedTuple[]
    driven=!iszero(spec["bias_force_N"]) || !iszero(spec["pulse_force_N"])
    for step in trajectory
        y=step.evaluation
        dt=y.time-before.time
        step.step_method==:backward_euler && isapprox(dt,config["run"]["step_s"];rtol=1e-12) ||
            throw(ArgumentError("moving-face work needs the actual contracted step width"))
        read(k)=val(y,k)
        pressure=dot(volumes,read("electron_pdv").+read("ion_pdv"))
        x=(;speed=read("speed"),voltage=read("drive_voltage"),pressure_force_N=read("pressure_force"),
            pdv_W=pressure,pinch_W=read("coaxial_field_work"),ohmic_W=read("ohmic_power"),supply_W=read("supply_power"),
            actuator_W=driven ? read("actuator_draw")-read("actuator_heat_rejection") : 0.,
            drag_W=read("liner_drag_power"),recovery_ohm=recovery===nothing ? 0. : recovery.values["load_resistance"],
            buffer_time_s=recovery===nothing ? nothing : recovery.values["capacitor_time"],
            switch_W=recovery===nothing ? 0. : read("recovery_switch_heat"),
            bus_W=recovery===nothing ? 0. : read("recovery_bus_power"))
        if modes!==nothing
            x=merge(x,(;sheet_work_W=read("sheet_work"),sheet_terminal_W=read("sheet_terminal"),
                sheet_heat_W=read("sheet_heat"),sheet_draw_W=read("sheet_draw"),sheet_dump_W=read("sheet_dump")))
        end
        a=state(before)
        b=state(y)
        meter=moving_absorber_step(a,b,x,circuit,K,length_m,dt)
        added=modes===nothing ? (;) : (;sheet=winding_mode_balance(modes,a,b,dt,x,r0))
        push!(rows,(;start_s=before.time,end_s=y.time,a,b,x,meter...,added...))
        before=y
    end
    boundaries=account["boundaries"]
    function check(id,direction,key)
        measured=sum(getproperty(r,key) for r in rows)
        isapprox(boundaries[id][direction],measured;rtol=1e-10,atol=0.) ||
            throw(ArgumentError("absorber and boundary meters disagree for "*id))
        measured
    end
    check("radial_liner_dissipation","energy_output_J",:drag_J)
    if driven
        draw=boundaries["radial_actuator_supply"]["energy_input_J"]
        rejection=boundaries["radial_actuator_rejection"]["energy_output_J"]
        abs(draw-rejection-sum(r.actuator_J for r in rows))<=1e-10*max(draw,rejection) ||
            throw(ArgumentError("actuator meter differs from signed mechanical work"))
    end
    supply=check("pinch_circuit_supply","energy_input_J",:supply_J)
    joule=check("pinch_circuit_ohmic_rejection","energy_output_J",:joule_J)
    bus=recovery===nothing ? 0. : check(F.module_name(recovery,"bus"),"energy_output_J",:recovery_bus_J)
    electric=get(account["energy"],"finite_electric",nothing)
    electric!==nothing && get(electric,"metering","")=="plant_conversions" ||
        throw(ArgumentError("moving circuit requires independent plant conversion meters"))
    meters=check_moving_electric_meter(boundaries,electric)
    aux=meters["auxiliary"]
    isapprox(aux["pinch_circuit_supply"],supply;rtol=1e-10,atol=0.) &&
        (!driven || isapprox(aux["radial_actuator_supply"],draw;rtol=1e-10,atol=0.)) &&
        (recovery===nothing || isapprox(meters["electric_output"][F.module_name(recovery,"bus")],bus;
            rtol=1e-10,atol=0.)) || throw(ArgumentError("moving actuator, supply or recovery meter differs"))
    defect=maximum(r.worst for r in rows)
    conversion_support=moving_conversion_support(rows,electric,bus)
    added=(;)
    if modes!==nothing
        sums(k)=sum(getproperty(r.sheet,k) for r in rows)
        incoming=sums(:draw_J);loss=sums(:dump_J);heating=sums(:heat_J)
        isapprox(aux["sheet_winding_supply"],incoming;rtol=1e-10) &&
            isapprox(boundaries["sheet_terminal_rejection"]["energy_output_J"],loss;rtol=1e-10) &&
            isapprox(boundaries["sheet_heat_rejection"]["energy_output_J"],heating;rtol=1e-10) ||
            throw(ArgumentError("winding supply, dump or eddy heat differs from accepted meters"))
        defect=max(defect,maximum(r.sheet.worst for r in rows))
        surface=winding_surface_history(rows,modes,config)
        affine=sheet_affine_meter(modes,rows,sheet["supply_efficiency"])
        onset=if iszero(start.time)
            S=SheetInterval
            thermal=S(0.)
            for id in ("electron_energy","ion_energy")
                density=start.y[plan.state_blocks_by_id["semantic_state_"*id].value_range]
                length(density)==length(volumes) || throw(DimensionMismatch("initial thermal cells"))
                for (u,V) in zip(density,volumes)
                    thermal+=S(u)*S(V)
                end
            end
            sheet_initial_power(modes,first(rows).a,spec,K,thermal)
        else
            (;scope="No initial state in this observation")
        end
        added=(;winding_sheet=(;modes,surface,affine,onset,draw_J=incoming,dump_J=loss,heat_J=heating,
            terminal_J=sums(:terminal_J),mechanical_J=sums(:mechanical_J),stored_J=last(rows).sheet.stored_J,
            moving_mesh_nonlinearity=surface.moving_mesh_nonlinearity,
            switch_supply_uncertainty=switch_supply_bounds(sheet,conversion_support,incoming,
                surface.moving_mesh_nonlinearity.nonlinearity_energy_bound_J),
            scope="Small motions with audited moving-mesh nonlinearity bound and optional switch/supply efficiency uncertainty. Dump dissipates negative terminal work."))
    end
    moving=any(r->r.b.radius_m!=r.a.radius_m,rows)
    winding=haskey(config["geometry"],"curve_coils") ? winding_absorber_meter(rows,config,account) : nothing
    (;rows,winding,added...,conversion_support,maximum_relative_defect=defect,moving,supply_J=supply,joule_J=joule,bus_J=bus,
        recovered=moving && bus>0 && defect<1e-10,
        scope="moving thin coaxial sheet, existing electrical boundaries counted once")
end

"""Cancel the measured internal transfers of one finite reactor window.

The plasma's actual stored energy is retained. Neutronic Q remains a signed
non-fusion input, distinct from DT release. `plant_balance` is the independent
one-second warm/cold/electric audit returned by `evaluate_plant_3d`, including
the real primary enthalpy and pump-work cancellation. The exact window length
converts its mean powers to energy; a successful audit does not prove steady
operation or bound any omitted transport process.
"""
function reactor_energy_audit(window,transports,source_rates_s,recovered_powers_W,plant_balance;dec_transfer_W=0.,operation=nothing)
    F=FusionConceptStage01;N=Neutronics
    length(transports)==length(source_rates_s)>0 && all(x->isfinite(x)&&x>0,source_rates_s) ||
        throw(ArgumentError("one positive source rate per neutron response required"))
    window.balance.independent_balance<1e-6 && plant_balance.relative_defect<1e-6 ||
        throw(ArgumentError("component energy audits must pass before transfer cancellation"))
    same(a,b)=abs(a-b)<=1e-12max(abs(a),abs(b),floatmin(Float64))
    same(sum(source_rates_s),window.source_rate_s) || throw(ArgumentError("burn and neutron rates differ"))
    moments=burn_shell_neutron_moments(window)
    if moments!==nothing
        length(source_rates_s)==length(moments.rates_s) && all(same.(source_rates_s,moments.rates_s)) &&
            all(same(t.mean[1],E) for (t,E) in zip(transports,moments.energies_eV)) ||
            throw(ArgumentError("neutron response differs from shell source history"))
    end
    source_W=Q_W=deposition_W=escape_W=0.
    for (r,rate) in zip(transports,source_rates_s)
        (get(r,:bounded_nuclear_Q,false) || (r.nuclear_Q_complete && iszero(r.mean[12]))) &&
            r.mean[13]==r.mean[19]==r.mean[20]==0 ||
            throw(ArgumentError("unresolved nuclear Q or transported inventory prevents a complete reactor audit"))
        b=N.neutron_energy_balance(r.mean[1],[r.mean[2]],r.mean[3:4];
            escaped_neutron_eV=r.mean[5],escaped_photon_eV=r.mean[6])
        b.relative_defect<1e-12 || throw(ArgumentError("neutron response has no strict macroscopic energy closure"))
        conversion=rate*F.Types.SI_ELEMENTARY_CHARGE_C
        source_W+=r.mean[1]*conversion;Q_W+=r.mean[2]*conversion
        deposition_W+=sum(r.mean[3:4])*conversion;escape_W+=sum(r.mean[5:6])*conversion
    end
    same(source_W,window.neutron_power_W) || throw(ArgumentError("burn and transport source energies differ"))
    plant=plant_balance.signed_contributions
    required=("nuclear_heat","surface_heat","auxiliary_transfer_to_plasma")
    all(k->haskey(plant,k),required) || throw(ArgumentError("complete plant transfer audit required"))
    same(get(plant,"DEC_incident_ions",0.),dec_transfer_W) && dec_transfer_W>=0 ||
        throw(ArgumentError("DEC power needs a spectrum bound to this burn window"))
    if dec_transfer_W>0
        !haskey(recovered_powers_W,"fast_alpha_wall") && same(dec_transfer_W,-window.signed_boundary_powers_W["fast_alpha_wall"]) ||
            throw(ArgumentError("same-window alpha losses must feed only one plant boundary"))
    end
    same(plant["nuclear_heat"],deposition_W) || throw(ArgumentError("plant and neutron deposited powers differ"))
    same(plant["auxiliary_transfer_to_plasma"],-window.signed_boundary_powers_W["auxiliary_heating"]) ||
        throw(ArgumentError("plasma auxiliary work is not the plant's deposited power"))
    fuel_service=get(plant,"fuel_feed_transfer_to_plasma",0.)
    fuel_ports=("quasineutral_fuel","edge_neutral_gas")
    if !iszero(fuel_service)
        fuel_service<0 && all(k->haskey(window.signed_boundary_powers_W,k),fuel_ports) &&
            same(fuel_service,-sum(window.signed_boundary_powers_W[k] for k in fuel_ports)) ||
            throw(ArgumentError("plant fuel heating differs from the measured fuel-feed enthalpy"))
    end
    same(plant["surface_heat"],sum(values(recovered_powers_W))) ||
        throw(ArgumentError("plant heat differs from the declared transferred surface powers"))
    for (name,power) in recovered_powers_W
        name in ("escaping_neutrons","auxiliary_heating","nuclear_release_and_transmutation") &&
            throw(ArgumentError("an internal source cannot be recovered as wall heat"))
        haskey(window.signed_boundary_powers_W,name) && power>=0 &&
            same(power,-window.signed_boundary_powers_W[name]) ||
            throw(ArgumentError("surface recovery differs from its actual outgoing burn port"))
    end
    # Unrecovered radiation, particles, injected fuel and wall material stay
    # on the external boundary with the signs measured by the kinetic solve.
    powers=Dict{String,Float64}("fusion_DT_release"=>window.fusion_power_W,
        "non_fusion_nuclear_Q"=>Q_W,"escaping_neutron_photon_energy"=>-escape_W)
    for (name,power) in window.signed_boundary_powers_W
        name in ("escaping_neutrons","auxiliary_heating","nuclear_release_and_transmutation") && continue
        name in fuel_ports && !iszero(fuel_service) && continue
        name=="fast_alpha_wall" && dec_transfer_W>0 && continue
        haskey(recovered_powers_W,name) && continue
        powers["burn/"*name]=power
    end
    for (name,power) in plant
        (name in required || name in ("DEC_incident_ions","fuel_feed_transfer_to_plasma")) && continue
        powers["plant/"*name]=power
    end
    SI=F.Types;unit=SI.TypedPhysicalType(SI.parse_si_unit("J"),SI.FieldShape())
    typed(x)=F.TypedPhysicalValue(Float64(x),unit)
    evidence=operation===nothing ? nothing : reactor_operation_evidence(window,operation.plant,operation.hybrid,
        operation.config,operation.feedback,operation.fuel_lower,operation.plasma_projection;
        screened=operation.screened,complete_coolant=operation.complete_coolant,fuel_trace=get(operation,:fuel_trace,nothing),
        thermal_trace=get(operation,:thermal_trace,nothing))
    if evidence!==nothing && haskey(evidence,"periodic_wall_range_K")
        # Retain the independent observations even when no valid transient
        # electric meter exists. A rejected orbit cannot enter gain accounting.
        record=get(operation,:case_evidence,nothing)
        if record!==nothing
            keys_to_keep=("start_s","end_s","cycle_gaps","periodic_wall_range_K","periodic_fuel_start",
                "sampling_lower_periodic_start","kinetic_cycle","hybrid_cycle","tritium_cycle")
            record("periodic_wall_rejection",Dict(k=>evidence[k] for k in keys_to_keep if haskey(evidence,k)))
        end
        throw(DomainError(evidence["periodic_wall_range_K"],"periodic wall outside limits"))
    end
    evidence===nothing || reactor_thermal_powers!(powers,evidence,window.duration_s)
    terms=Dict(k=>typed(p*window.duration_s) for (k,p) in powers)
    initial=window.initial_stored_energy_J;final=window.final_stored_energy_J
    scale=max(abs(initial),abs(final),sum(abs(v.value) for v in values(terms)),floatmin(Float64))
    balance=F.independent_balance(typed(initial),typed(final),terms;
        required=collect(keys(terms)),scale,tolerance=1e-6)
    ledger=Dict("initial_stored_energy_J"=>initial,"final_stored_energy_J"=>final,
        "signed_contributions_J"=>balance.signed_contributions,"relative_defect"=>balance.relative_defect)
    residuals=reactor_window_residuals(window)
    if evidence!==nothing
        response=get(operation,:perturbation,nothing)
        response===nothing || (evidence["hybrid_perturbation_window"]=response)
        for key in ("steady_gaps","cycle_gaps","electric_inventory")
            residuals[key]=evidence[key]
        end
    end
    if evidence!==nothing && get(evidence,"fuel_reference_pending",false)
        # Record the other gates before charging the outstanding grid
        # comparison. This first solve remains an unqualified finite window.
        evidence["unpaired_fuel_baseline"]=isempty(evidence["steady_gaps"]) &&
            !haskey(residuals,"gap") && 0<=balance.relative_defect<1e-6 && reactor_ledger_conserves(ledger) &&
            get(get(evidence,"steady_overlap",Dict()),"model_contract_numerical_verified",false)===true
        push!(evidence["steady_gaps"],"missing matched fuel refinement")
    end
    regime=reactor_operating_regime(evidence,residuals,balance.relative_defect,ledger)
    (;balance,ledger,window_residuals=residuals,operation_evidence=evidence,
        external_mean_powers_W=powers,source_neutron_power_W=source_W,
        non_fusion_nuclear_Q_W=Q_W,nuclear_deposition_W=deposition_W,
        fusion_release_W=window.fusion_power_W,stored_energy_change_J=final-initial,
        operating_regime=regime,steady_or_cycle_closure_established=regime!="finite_window",
        l5_full_all_physics_pillars_closed=false,full_physics_verified_net_gain=false)
end

function reactor_operating_regime(e,residuals,defect,ledger)
    finite="finite_window"
    e isa AbstractDict && !haskey(residuals,"gap") && 0<=defect<1e-6 &&
        reactor_ledger_conserves(ledger) || return finite
    isempty(get(e,"steady_gaps",["missing"])) && return "steady"
    isempty(get(e,"cycle_gaps",["missing"])) || return finite
    get(get(e,"joint_breeding",Dict()),"continuous_supply_established",false)===true || return finite
    meters=get(e,"phase_meters",Dict())
    get(meters,"status",nothing)=="reconciled" && isempty(get(meters,"unmetered",["missing"])) || return finite
    k=get(e,"kinetic_cycle",Dict())
    n=get(k,"cycles",0)
    tol=get(k,"reset_tolerance",NaN)
    n isa Int && n>=2 && n==length(get(meters,"cycles",())) && 0<tol<=1e-2 || return finite
    services=get(e,"service_models",())
    length(services)==4n && all(s->get(s,"model_contract_numerical_verified",false)===true,services) || return finite
    heat=get(e,"thermal_cycle",Dict())
    get(heat,"all_electric_steps",false) && get(heat,"reset_tolerance",nothing)==tol &&
        0<=get(heat,"service_storage_defect",Inf)<=tol || return finite
    labels=("preparation","operation","recovery","reset")
    for name in ("kinetic_cycle","thermal_cycle","tritium_cycle","hybrid_cycle")
        audit=get(e,name,Dict())
        rows=get(audit,"phases",())
        get(audit,"status",nothing)=="computed" && length(rows)==4n || return finite
        for (i,row) in enumerate(rows)
            ref=k["phases"][i]
            if i>1
                get(ref,"start_s",NaN)==get(k["phases"][i-1],"end_s",NaN) || return finite
            end
            get(row,"cycle",0)==cld(i,4) && get(row,"phase","")==labels[mod1(i,4)] &&
                all(t->isapprox(get(row,t,NaN),get(ref,t,NaN);rtol=1e-12,atol=0),("start_s","end_s")) &&
                ref["end_s"]>ref["start_s"] || return finite
        end
    end
    "closed_cycle"
end

function reactor_ledger_conserves(ledger)
    ledger isa AbstractDict || return false
    initial=get(ledger,"initial_stored_energy_J",nothing)
    final=get(ledger,"final_stored_energy_J",nothing)
    recorded=get(ledger,"relative_defect",nothing)
    terms=get(ledger,"signed_contributions_J",nothing)
    all(FusionConceptStage01.card_number,(initial,final,recorded)) && min(initial,final,recorded)>=0 || return false
    required=("fusion_DT_release","non_fusion_nuclear_Q","escaping_neutron_photon_energy")
    terms isa AbstractDict && all(k->haskey(terms,k),required) &&
        all(k->k isa AbstractString,keys(terms)) && all(FusionConceptStage01.card_number,values(terms)) || return false
    scale=max(initial,final,sum(abs,values(terms)),floatmin(Float64))
    signed=0.
    for key in sort!(collect(keys(terms)))
        signed+=terms[key]
    end
    residual=abs((final-initial)-signed)/scale
    isfinite(scale) && max(recorded,residual)<1e-6 && isapprox(recorded,residual;atol=8eps(),rtol=0)
end

"""Reintegrate measured kinetic steps only. A plant power solution has no reset trajectory."""
function reactor_window_residuals(w)
    rows=get(w,:step_observations,nothing)
    (rows===nothing || isempty(rows)) && return Dict("gap"=>"missing kinetic steps")
    same(a,b)=isapprox(a,b;rtol=1e-12,atol=0)
    t=w.time_start_s
    ports=Dict(k=>0. for k in keys(w.signed_boundary_powers_W))
    scale=copy(ports)
    seen=Set{String}()
    for (i,r) in enumerate(rows)
        same(t,r.time_start_s) && r.time_end_s>t && same(r.time_end_s,w.time_start_s+i*w.integration_step_s) ||
            throw(ArgumentError("discontinuous kinetic window"))
        t=r.time_end_s
        for (k,J) in r.boundary_J
            haskey(ports,k) && isfinite(J) || throw(ArgumentError("unaccounted kinetic port $k"))
            push!(seen,k)
            ports[k]+=J
            scale[k]+=abs(J)
        end
    end
    seen==keys(ports) && same(t,w.time_end_s) && same(length(rows)*w.integration_step_s,w.duration_s) ||
        throw(ArgumentError("incomplete kinetic window"))
    for (k,W) in w.signed_boundary_powers_W
        abs(ports[k]-W*w.duration_s)<=1e-12*scale[k] ||
            throw(ArgumentError("kinetic integral differs for $k"))
    end
    a=w.initial_moments
    b=last(rows).inventory
    b==w.terminal_inventory_moments && a["species"]==b["species"] && a["volume_m3"]==b["volume_m3"] ||
        throw(ArgumentError("kinetic inventory endpoints disagree"))
    V=a["volume_m3"]
    delta(k)=V.*(b[k].-a[k])
    dE=w.final_stored_energy_J-w.initial_stored_energy_J
    Dict{String,Any}("start_s"=>w.time_start_s,"end_s"=>t,"steps"=>length(rows),
        "species"=>a["species"],"particle_change"=>delta("density_m3"),
        "kinetic_change_J"=>delta("kinetic_energy_J_m3"),
        "fast_alpha_change"=>delta("fast_alpha_density_m3"),
        "fast_alpha_change_J"=>delta("fast_alpha_energy_J_m3"),
        "stored_change_J"=>dE,"boundary_J"=>ports,"balance_residual_J"=>dE-sum(values(ports)),
        "recovery_gap_J"=>max(-dE,0.),"recovery_scope"=>"plasma endpoints only",
        "steady_gaps"=>["force and drive history","magnetic storage","wall, blanket and coolant transients","fuel cycle inventory"],
        "cycle_gaps"=>["phase and reset history","recharge input","repeated same-phase states and meters"])
end

"""Meter electric export and the least work needed to restore depleted stores.

The ideal debit is an upper limit on net export after replacement. It is
not a measured recharge efficiency. Increases of other stores cannot
cancel a missing reservoir, and metered recharge is already in the loads.
"""
function reactor_electric_inventory(gross_W,loads_W,duration_s,initial_J,terminal_J;
        integrated_changes_J=Dict{String,Float64}())
    nonnegative(x)=FusionConceptStage01.card_number(x) && x>=0
    !isempty(initial_J) && keys(initial_J)==keys(terminal_J) &&
        all(nonnegative,values(initial_J)) && all(nonnegative,values(terminal_J)) ||
        throw(ArgumentError("matching nonnegative energy inventories required"))
    nonnegative(gross_W) && !isempty(loads_W) && all(nonnegative,values(loads_W)) &&
        nonnegative(duration_s) && duration_s>0 || throw(ArgumentError("invalid electric meters or duration"))
    changes=Dict(k=>terminal_J[k]-v for (k,v) in initial_J)
    # Directly integrated changes retain sub-ulp transfers from large
    # thermal inventories. Never debit both these and their endpoints.
    for (k,value) in integrated_changes_J
        k isa AbstractString && !haskey(changes,k) && FusionConceptStage01.card_number(value) ||
            throw(ArgumentError("duplicate or invalid integrated inventory"))
        changes[k]=value
    end
    depletion=sum(v->max(0.,-v),values(changes))
    recirc=sum(values(loads_W))*duration_s
    gross=gross_W*duration_s
    net=gross-recirc
    all(isfinite,(depletion,recirc,gross,net,net-depletion)) || throw(ArgumentError("overflow in electric ledger"))
    Dict{String,Any}("gross_J"=>gross,"recirculating_J"=>recirc,
        "loads_J"=>Dict(k=>v*duration_s for (k,v) in loads_W),
        "finite_net_J"=>net,"store_changes_J"=>changes,"minimum_recharge_J"=>depletion,
        "ideal_restored_net_J"=>net-depletion,
        "scope"=>"measured stores only; excludes unmeasured reset work and conversion losses")
end

# The CT state is the plasma perturbation. Include its cross term with the
# immutable background by summing face fluxes before integrating B²/(2μ₀).
function reactor_field_energy!(total,state,background,grid)
    M=GK.MHD3D.M
    for (out,x,y) in zip(M.face_arrays(total),M.face_arrays(state.field),M.face_arrays(background))
        out.=x.+y
    end
    nr,nz,np=grid.cells
    energy=sum(M.magnetic_energy_density(total,grid,i,j,k)*grid.volume[i]
        for i in 1:nr,j in 1:nz,k in 1:np)
    isfinite(energy) && energy>=0 || throw(DomainError(energy,"nonphysical field energy"))
    energy
end

function reactor_field_history(initial,state,grid)
    M=GK.MHD3D.M
    # Include momentum as well as internal energy. Scale zero-initial
    # momenta by the local acoustic momentum scale, not the field energy.
    scale=sqrt.(initial.mass.*initial.energy)
    all(x->isfinite(x) && x>0,scale) || throw(ArgumentError("invalid hybrid momentum scale"))
    worst=0.
    for (a,b) in zip(M.fluid_arrays(initial),M.fluid_arrays(state))
        if a===initial.angular_momentum
            error=maximum(abs.(a.-b)./(scale.*grid.r))
        elseif a===initial.radial_momentum || a===initial.axial_momentum
            error=maximum(abs.(a.-b)./scale)
        else
            error=maximum(abs.(a.-b)./abs.(a))
        end
        worst=max(worst,error)
    end
    worst
end

# Keep the original trajectory intact for ledger closure. Only stationarity
# uses this suffix, with the checkpoint itself as the first observation.
function kinetic_observation(w,warm)
    warm===nothing && return w
    cut=preheat_integer_steps(warm,w.integration_step_s)
    rows=w.step_observations
    iszero(w.time_start_s) && 1<=cut<length(rows) &&
        isapprox(rows[cut].time_end_s,warm;rtol=1e-12,atol=0) &&
        rows[cut].time_end_s==rows[cut+1].time_start_s ||
        throw(ArgumentError("incomplete kinetic preheat history"))
    suffix=view(rows,cut+1:length(rows))
    dt=w.integration_step_s
    span=w.time_end_s-warm
    all(i->isapprox(suffix[i].time_start_s,warm+(i-1)*dt;rtol=1e-12,atol=0) &&
        isapprox(suffix[i].time_end_s,warm+i*dt;rtol=1e-12,atol=0),eachindex(suffix)) &&
        isapprox(span,length(suffix)*dt;rtol=1e-12,atol=0) ||
        throw(ArgumentError("misaligned kinetic observation"))
    initial=rows[cut].inventory
    shells=w.initial_shell_moments===nothing ? nothing : [s.inventory for s in rows[cut].shell_observations]
    powers=Dict(k=>sum(r.boundary_J[k] for r in suffix)/span for k in keys(w.signed_boundary_powers_W)
        if all(r->haskey(r.boundary_J,k),suffix))
    keys(powers)==keys(w.signed_boundary_powers_W) ||
        throw(ArgumentError("missing signed observation port"))
    (;initial_moments=initial,initial_shell_moments=shells,step_observations=suffix,
        signed_boundary_powers_W=powers,window_throughput_W=sum(abs,values(powers)),
        initial_stored_energy_J=reactor_kinetic_storage(initial),w.final_stored_energy_J,
        time_start_s=warm,w.time_end_s,duration_s=span,integration_step_s=dt)
end

# Compare every recorded inventory and every signed port. A small absolute
# change in a large initial store during a short run is insufficient.
function kinetic_stationarity(w)
    reference=w.initial_moments
    function drift(a,b)
        a["species"]==b["species"] && a["volume_m3"]==b["volume_m3"] ||
            throw(ArgumentError("changing kinetic inventory basis"))
        maximum(("density_m3","kinetic_energy_J_m3","fast_alpha_density_m3","fast_alpha_energy_J_m3")) do k
            x=a[k];y=b[k]
            all(isfinite,x) && all(isfinite,y) || throw(ArgumentError("nonfinite kinetic inventory"))
            maximum(abs.(x.-y)./max.(abs.(x),abs.(y),floatmin(Float64)))
        end
    end
    state_drift=port_drift=0.
    initial_shells=get(w,:initial_shell_moments,nothing)
    scale=w.window_throughput_W
    isfinite(scale) && scale>0 || throw(ArgumentError("positive energy throughput required"))
    for row in w.step_observations
        state_drift=max(state_drift,drift(reference,row.inventory))
        if initial_shells!==nothing
            length(row.shell_observations)==length(initial_shells) ||
                throw(ArgumentError("missing steady shell trajectory"))
            for (a,r) in zip(initial_shells,row.shell_observations)
                state_drift=max(state_drift,drift(a,r.inventory))
            end
        end
        ismissing(port_drift) && continue
        for (k,power) in w.signed_boundary_powers_W
            # A port absent from a sparse step ledger precludes a
            # complete duty estimate; do not infer a zero measurement.
            if !haskey(row.boundary_J,k)
                port_drift=missing
                break
            end
            measured=row.boundary_J[k]/w.integration_step_s
            port_drift=max(port_drift,abs(power-measured)/max(abs(power),1e-6scale))
        end
    end
    change=abs(w.final_stored_energy_J-w.initial_stored_energy_J)
    throughput=w.duration_s*scale
    stored=max(w.initial_stored_energy_J,w.final_stored_energy_J,floatmin(Float64))
    (;state_drift,port_drift,relative_storage_drift=change/throughput,
        energy_turnovers=throughput/(2stored),energy_turnover_s=2stored/scale)
end

# Retain the actual per-isotope surface and bypass meters. Gross recycling
# is already inside the SOL solution, never a credit to the plant reserve.
# Eliminate cells starting at the upstream end, opposite to the forward
# model. Recover the hot composition from the recorded wall boundary,
# then each last-recombination contribution and both CX directions.
# Never reconstruct tiny entries as differences of bulk transfers.
function check_sol_neutral_origins(r)
    cells=r.sol_cell_atoms
    !isempty(cells) || throw(ArgumentError("missing SOL cells"))
    origins=Dict(k=>zeros(2) for k in ("ionized_feed","ionized_wall","cx_feed","cx_wall",
        "escape_feed","escape_wall","gas_in","upstream","recycled","target_incident",
        "ionized_recombined","cx_recombined","escape_recombined","target_cx","other_cx","recombined"))
    for cell in cells
        n=length(cell["flux"])
        n>=3 && all(k->length(cell[k])==n && all(x->isfinite(x)&&x>=0,cell[k]),
            ("flux","ion","cx","target_cx","capture","survived")) ||
            throw(ArgumentError("invalid SOL channel array"))
        for k in ("upstream","gas_in","target_incident","recycled")
            length(cell[k])==2 && all(x->isfinite(x)&&x>=0,cell[k]) ||
                throw(ArgumentError("invalid SOL isotope inlets"))
            origins[k].+=cell[k]
        end
        total=sum(cell["gas_in"])+sum(cell["recycled"])
        previous=sum(cell["upstream"])
        for i in 1:n
            isapprox(previous+cell["ion"][i],cell["flux"][i]+cell["capture"][i];rtol=1e-12) &&
                cell["target_cx"][i]<=cell["cx"][i] || throw(ArgumentError("inconsistent SOL ion cell"))
            previous=cell["flux"][i]
        end
        isapprox(previous,sum(cell["target_incident"]);rtol=1e-12) &&
            isapprox(r.sol_recycling.*cell["target_incident"],cell["recycled"];rtol=1e-12) ||
            throw(ArgumentError("inconsistent SOL cell recycling"))
        # H_i = A_i H_inlet + B_i N_i using only the preceding cells.
        A=zeros(n);B=zeros(n)
        a=1.;b=0.
        g=sum(cell["upstream"])
        g>0 || throw(ArgumentError("missing incident SOL ions"))
        inlet=cell["upstream"]./g
        for i in 1:n
            f=cell["survived"][i]
            t=f+cell["capture"][i]
            fresh=cell["ion"][i]+cell["cx"][i]
            inherited=g*a
            local_cold=fresh+(iszero(t) ? 0. : g*b*(f/t))
            a=inherited/(inherited+local_cold)
            b=local_cold/(inherited+local_cold)
            A[i]=a;B[i]=b
            g=cell["flux"][i]
        end
        weight=iszero(total) ? 0. : inv(total)
        secondary=zeros(2)
        for i in n:-1:1
            remaining=cell["survived"][i]
            next=remaining+cell["capture"][i]
            for (kind,key) in (("feed","gas_in"),("wall","recycled"))
                origins["ionized_"*kind].+=(weight*cell["ion"][i]).*cell[key]
                origins["cx_"*kind].+=(weight*cell["cx"][i]).*cell[key]
                i==1 && (origins["escape_"*kind].+=(weight*remaining).*cell[key])
            end
            neutral=secondary.+weight.*(cell["gas_in"].+cell["recycled"])
            hot=A[i].*inlet.+B[i].*neutral
            if i==n
                all(isapprox.(hot.*g,cell["target_incident"];rtol=1e-10,atol=0.)) ||
                    throw(ArgumentError("reconstructed target ions differ from SOL endpoint"))
            end
            origins["target_cx"].+=hot.*cell["target_cx"][i]
            origins["other_cx"].+=hot.*(cell["cx"][i]-cell["target_cx"][i])
            origins["recombined"].+=hot.*cell["capture"][i]
            origins["ionized_recombined"].+=secondary.*cell["ion"][i]
            origins["cx_recombined"].+=secondary.*cell["cx"][i]
            i==1 && (origins["escape_recombined"].+=secondary.*remaining.+hot.*cell["capture"][i])
            if iszero(next)
                fill!(secondary,0.)
                weight=0.
            else
                secondary.=(remaining/next).*secondary.+(cell["capture"][i]/next).*hot
                weight*=remaining/next
            end
        end
    end
    for (k,v) in origins
        expected=k=="target_cx" ? r.sol_cx_target_atoms : k=="other_cx" ? r.sol_cx_other_atoms :
            k=="target_incident" ? r.sol_incident_atoms :
            k=="recycled" ? r.sol_return_atoms : r.sol_reactions_atoms[k]
        all(isapprox.(v,expected;rtol=1e-6,atol=0.)) ||
            throw(ArgumentError("cell survival differs from SOL origin "*k))
    end
end

function reactor_isotope_exhaust(rows)
    all(x->hasproperty(x,:sol_incident_atoms),rows) || throw(ArgumentError("missing isotope target meters"))
    R=first(rows).sol_recycling
    0<=R<1 && all(x->x.sol_recycling==R,rows) || throw(ArgumentError("inconsistent SOL recycling"))
    pump=sum(r.sol_pumped_atoms for r in rows)
    escape=sum(r.sol_escape_atoms for r in rows)
    incoming=sum(r.sol_incident_atoms for r in rows)
    returned=sum(r.sol_return_atoms for r in rows)
    resolved=hasproperty(first(rows),:sol_reactions_atoms)
    all(r->hasproperty(r,:sol_reactions_atoms)==resolved,rows) ||
        throw(ArgumentError("partial SOL isotope reaction history"))
    if resolved
        all(r->hasproperty(r,:sol_cell_atoms),rows) || throw(ArgumentError("missing SOL isotope origins"))
        foreach(check_sol_neutral_origins,rows)
    end
    channels=("upstream","gas_in","ionized","ionized_wall","ionized_feed","ionized_recombined","cx_ions","recombined",
        "cx_wall","cx_feed","cx_recombined","escape_wall","escape_feed","escape_recombined")
    hot_defect=cold_defect=0.
    cx_geometry=hasproperty(first(rows),:sol_cx_target_atoms)
    all(r->hasproperty(r,:sol_cx_target_atoms)==hasproperty(r,:sol_cx_other_atoms)==cx_geometry,rows) ||
        throw(ArgumentError("partial CX target history"))
    for r in rows, i=1:2
        if cx_geometry
            target=r.sol_cx_target_atoms[i];other=r.sol_cx_other_atoms[i]
            all(x->isfinite(x) && x>=0,(target,other)) &&
                isapprox(target+other,-r.particle_ports["cx_neutrals"][i];rtol=1e-12) ||
                throw(ArgumentError("CX directions differ from the isotope loss port"))
        end
        a=r.sol_incident_atoms[i];b=r.sol_return_atoms[i];p=r.sol_pumped_atoms[i];e=r.sol_escape_atoms[i]
        caught=if hasproperty(r,:sol_captured_atoms)
            inlet=r.sol_uncollected_inlet_atoms[i]
            captured=r.sol_captured_atoms[i]
            dt=r.time_end_s-r.time_start_s
            request=sum(r.sol_uncollected_inlet_atoms)*r.sol_collector_unlimited_fraction/dt
            0<r.sol_collection_fraction<=r.sol_collector_unlimited_fraction<1 && 0<=captured<=p &&
                isapprox(request,r.sol_collector_requested_s;rtol=1e-12) &&
                r.sol_collector_limited==(r.sol_collector_requested_s>r.sol_collector_rating_s) &&
                isapprox(sum(r.sol_captured_atoms)/dt,min(request,r.sol_collector_rating_s);rtol=1e-12) &&
                isapprox(inlet,captured+e;rtol=1e-12) &&
                isapprox(captured,inlet*r.sol_collection_fraction;rtol=1e-12) ||
                throw(ArgumentError("cold collection and isotope meters differ"))
            captured
        else
            0.
        end
        if resolved
            m=r.sol_reactions_atoms
            all(k->haskey(m,k) && length(m[k])==2 && all(x->isfinite(x)&&x>=0,m[k]),channels) ||
                throw(ArgumentError("invalid isotope reaction channels"))
            v(k)=m[k][i]
            ion=v("ionized")
            isapprox(ion,v("ionized_wall")+v("ionized_feed")+v("ionized_recombined");rtol=1e-12) ||
                throw(ArgumentError("SOL ionization origin differs from total"))
            isapprox(v("cx_ions"),sum(v("cx_"*s) for s in ("wall","feed","recombined"));rtol=1e-12) &&
                isapprox(e+caught,sum(v("escape_"*s) for s in ("wall","feed","recombined"));rtol=1e-12) ||
                throw(ArgumentError("cold isotope exit partition differs from measured flux"))
            for (source,inlet) in (("wall",b),("feed",v("gas_in")),("recombined",v("recombined")))
                exit=v("ionized_"*source)+v("cx_"*source)+v("escape_"*source)
                isapprox(inlet,exit;rtol=1e-6,atol=0.) ||
                    throw(ArgumentError("cold isotope origin mismatch: "*source))
            end
            hot_in=v("upstream")+ion+v("cx_ions")
            hot_out=a+v("recombined")-r.particle_ports["cx_neutrals"][i]
            cold_in=b+v("recombined")+v("gas_in")
            cold_out=e+caught+ion+v("cx_ions")
            hot_defect=max(hot_defect,abs(hot_in-hot_out)/max(hot_in,hot_out,floatmin(Float64)))
            cold_defect=max(cold_defect,abs(cold_in-cold_out)/max(cold_in,cold_out,floatmin(Float64)))
        end
        all(x->isfinite(x) && x>=0,(a,b,p,e)) &&
            isapprox(b,R*a;rtol=1e-12) && isapprox(a+caught,b+p;rtol=1e-12) &&
            isapprox(p+e,-r.particle_ports["neutral_pump"][i];rtol=1e-12) ||
            throw(ArgumentError("inconsistent time-resolved isotope exhaust"))
    end
    cx=-sum(r.particle_ports["cx_neutrals"][1:2] for r in rows)
    all(x->isfinite(x) && x>=0,[pump;escape;cx]) &&
        isapprox(sum(incoming),sum(r.target_incident_atoms for r in rows);rtol=1e-12) &&
        isapprox(sum(incoming)*R,sum(r.recycled_atoms for r in rows);rtol=1e-12) &&
        isapprox(pump.+escape,-sum(r.particle_ports["neutral_pump"][1:2] for r in rows);rtol=1e-12) ||
        throw(ArgumentError("target, pump and isotope transfers differ"))
    result=Dict{String,Any}("species"=>["D","T"],"target_incident_atoms"=>incoming,"target_return_atoms"=>returned,
        "target_return_fraction"=>R,"sol_pumped_atoms"=>pump,"cold_escape_atoms"=>escape,"cx_atoms"=>cx)
    if resolved
        max(hot_defect,cold_defect)<1e-6 || throw(ArgumentError("SOL hot/cold isotope balance failed"))
        result["reactions_atoms"]=Dict(k=>sum(r.sol_reactions_atoms[k] for r in rows) for k in channels)
        result["maximum_hot_defect"]=hot_defect
        result["maximum_cold_defect"]=cold_defect
        result["reaction_scope"]="Mixed ion cells at common mass. Reionization classified by last neutral source. No credit for outgoing hot CX."
    end
    if cx_geometry
        result["cx_target_atoms"]=sum(r.sol_cx_target_atoms for r in rows)
        result["cx_other_atoms"]=sum(r.sol_cx_other_atoms for r in rows)
        result["cx_fate"]="isotropic disk interception only; subsequent retention, reionization and collection unmeasured"
    end
    result
end

function reactor_kinetic_storage(m)
    ionization=Edge.W_ionization_keV*Edge.keV_J*sum(Edge.charge_numbers[k]*m["density_m3"][k] for k in 5:7)
    m["volume_m3"]*(sum(m["kinetic_energy_J_m3"])+m["fast_alpha_energy_J_m3"]+ionization)
end

# A kinetic trajectory can falsify a proposed cycle on its own. It cannot
# establish a plant cycle from a thermal fixed point or from mean loads.
function reactor_kinetic_cycle_audit(w,task)
    F=FusionConceptStage01
    residuals=reactor_window_residuals(w)
    haskey(residuals,"gap") && throw(ArgumentError(residuals["gap"]))
    rows=w.step_observations
    times=[w.time_start_s;[r.time_end_s for r in rows]]
    grid=F.Accounting.cycle_sample_grid(task,times)
    tol=get(task,"reset_tolerance",1e-3)
    F.card_number(tol) && 0<tol<=1e-2 || throw(ArgumentError("invalid cycle tolerance"))
    states=[w.initial_moments;[r.inventory for r in rows]]
    function measured_state(m)
        m["species"]==first(states)["species"] || throw(ArgumentError("changed cycle species"))
        v=m["volume_m3"]
        result=v.*vcat(m["density_m3"],m["kinetic_energy_J_m3"],
            m["fast_alpha_density_m3"],m["fast_alpha_energy_J_m3"])
        all(isfinite,result) || throw(ArgumentError("invalid cycle moment"))
        result
    end
    y=measured_state.(states)
    if get(w,:initial_shell_moments,nothing)!==nothing
        for i in eachindex(states)
            groups=i==1 ? w.initial_shell_moments : [r.inventory for r in rows[i-1].shell_observations]
            length(groups)==length(w.initial_shell_moments) || throw(ArgumentError("missing cycle shell inventory"))
            append!(y[i],reduce(vcat,measured_state.(groups)))
            exterior=last(rows[max(1,i-1)].shell_observations)
            if hasproperty(exterior,:neutral)
                for isotope in exterior.neutral
                    append!(y[i],i==1 ? isotope.before : isotope.after)
                end
            end
            if hasproperty(exterior,:flight)
                push!(y[i],i==1 ? exterior.flight.initial : exterior.flight.final)
            end
        end
    end
    storage=reactor_kinetic_storage.(states)
    isapprox(first(storage),w.initial_stored_energy_J;rtol=1e-12) &&
        isapprox(last(storage),w.final_stored_energy_J;rtol=1e-12) || throw(ArgumentError("cycle storage differs"))
    ports=sort!(collect(keys(w.signed_boundary_powers_W)))
    fluxes=map(rows) do r
        keys(r.boundary_J)==keys(r.particle_ports)==keys(w.signed_boundary_powers_W) ||
            throw(ArgumentError("a cycle step has unmeasured boundary ports"))
        rate=reduce(vcat,[vcat(r.boundary_J[k],r.particle_ports[k]) for k in ports])/(r.time_end_s-r.time_start_s)
        all(isfinite,rate) || throw(ArgumentError("invalid cycle boundary measurement"))
        rate
    end
    for k in ports
        total=sum(r.particle_ports[k] for r in rows)
        expected=w.duration_s.*w.signed_particle_ports_s[k]
        scale=sum(abs.(r.particle_ports[k]) for r in rows)
        all(abs.(total.-expected).<=1e-12.*scale) || throw(ArgumentError("particle integral differs for $k"))
    end
    normed(a,b,scale)=maximum(abs.(a.-b)./max.(scale,floatmin(Float64)))
    measured_cycle=FusionConceptStage01.Accounting.first_observed_cycle(task)
    first_index=grid.indexes[measured_cycle]
    suffix(v)=view(v,first(first_index):length(v))
    scales=mapreduce(v->abs.(v),(a,b)->max.(a,b),suffix(y))
    rates=[(y[i+1].-y[i])./(times[i+1]-times[i]) for i in eachindex(rows)]
    rate_scale=mapreduce(v->abs.(v),(a,b)->max.(a,b),suffix(rates))
    flux_scale=mapreduce(v->abs.(v),(a,b)->max.(a,b),suffix(fluxes))
    phases=Dict{String,Any}[]
    reset=state_error=rate_error=port_error=inventory_error=0.
    for (cycle,index) in pairs(grid.indexes)
        index.-first(index)==first_index.-first(first_index) ||
            throw(ArgumentError("different phase discretizations"))
        cycle>=measured_cycle && (reset=max(reset,normed(y[first(first_index)],y[last(index)],scales)))
        for (a,b) in zip(first(first_index):last(first_index),first(index):last(index))
            abs((times[b]-times[a])-(cycle-measured_cycle)*grid.period)<=1e-9*grid.period ||
                throw(ArgumentError("different accepted cycle sample times"))
            cycle>=measured_cycle || continue
            state_error=max(state_error,normed(y[a],y[b],scales))
            b==last(index) && continue
            rate_error=max(rate_error,normed(rates[a],rates[b],rate_scale))
            port_error=max(port_error,normed(fluxes[a],fluxes[b],flux_scale))
        end
        throughput=0.
        for j in 1:4
            lo=index[j];hi=index[j+1]
            segment=view(rows,lo:hi-1)
            heat=Dict(k=>sum(r.boundary_J[k] for r in segment) for k in ports)
            particles=Dict(k=>sum(r.particle_ports[k] for r in segment) for k in ports)
            change=storage[hi]-storage[lo]
            activity=sum(sum(abs,values(r.boundary_J)) for r in segment)
            activity>0 || throw(ArgumentError("phase with no resolved boundary activity"))
            throughput+=activity
            defect=abs(change-sum(values(heat)))/max(activity,storage[lo],storage[hi])
            defect<1e-6 || throw(ArgumentError("cycle phase energy imbalance"))
            gas=map(segment) do r
                hasproperty(r,:shell_observations) ? get(last(r.shell_observations),:neutral,nothing) : nothing
            end
            transfer=Dict{String,Any}()
            if any(!isnothing,gas)
                all(!isnothing,gas) || throw(ArgumentError("partial phase neutral history"))
                for k in (:admitted,:ionized,:pump,:escape)
                    transfer[string(k)]=[sum(getproperty(z[i],k) for z in gas) for i=1:2]
                end
                transfer["cx_net_ions"]=[sum(neutral_swap(z[i]) for z in gas) for i=1:2]
                transfer["before"]=[sum(first(gas)[i].before[1:3]) for i=1:2]
                transfer["after"]=[sum(last(gas)[i].after[1:3]) for i=1:2]
            end
            push!(phases,Dict("cycle"=>cycle,"phase"=>grid.names[j],"start_s"=>times[lo],"end_s"=>times[hi],
                "neutral_atoms"=>transfer,"isotope_exhaust"=>reactor_isotope_exhaust(segment),
                "boundary_J"=>heat,"particles"=>particles,"stored_change_J"=>change,"relative_defect"=>defect))
        end
        cycle>=measured_cycle && (inventory_error=max(inventory_error,abs(storage[last(index)]-storage[first(index)])/throughput))
    end
    worst=max(reset,state_error,rate_error,port_error,inventory_error)
    result=Dict{String,Any}("status"=>(worst<=tol ? "computed" : "not_met"),"cycles"=>grid.count,
        "period_s"=>grid.period,"phases"=>phases,"reset_defect"=>reset,"state_defect"=>state_error,
        "discrete_rate_defect"=>rate_error,"port_defect"=>port_error,"storage_defect"=>inventory_error,
        "initial_stored_energy_J"=>w.initial_stored_energy_J,"final_stored_energy_J"=>w.final_stored_energy_J,
        "scope"=>"measured kinetic steps only","reset_tolerance"=>tol)
    # A large transient can set an overly large scale. Independently
    # compare every adjacent post-warmup pair using only those two periods.
    # Keep all startup, absolute reset and conservation checks above.
    if preheat_boundary(task)!==nothing
        function adjacent(history,a,b;endpoints=false)
            last_offset=endpoints ? 0 : 1
            left=view(history,first(a):last(a)-last_offset)
            right=view(history,first(b):last(b)-last_offset)
            scale=mapreduce(x->abs.(x),(x,y)->max.(x,y),Iterators.flatten((left,right)))
            maximum(normed(x,y,scale) for (x,y) in zip(left,right))
        end
        repeats=map(task["preheat_cycles"]+2:grid.count) do i
            a,b=grid.indexes[i-1],grid.indexes[i]
            Dict{String,Any}("cycle"=>i,"state"=>adjacent(y,a,b;endpoints=true),
                "rates"=>adjacent(rates,a,b),"ports"=>adjacent(fluxes,a,b))
        end
        measured=maximum(max(r["state"],r["rates"],r["ports"]) for r in repeats)
        result["post_preheat_pairs"]=repeats
        result["post_preheat_defect"]=measured
        measured<=tol || (result["status"]="not_met")
    end
    result
end

# Follow D upstream through the injector. Only material which enters
# the measured pump can later reach processing. The flight inventory is
# ordered kinetic energy divided by the declared monoenergetic D energy.
# Subtract the two original states, not two pre-rounded totals. This
# preserves telescoping across cuts even when density or volume changes.
function reactor_d_ports(s)
    Q=Rational{BigInt}
    withdrawal,pump=Plant.deuterium_meter(s,Q)
    if hasproperty(s,:beam_meter)
        r=s.beam_meter
        beam=(r.transmitted_J...,r.initial_J,r.final_J)
        all(x->isfinite(x) && x>=0,beam) && sum(r.transmitted_J)/r.energy_J==s.transmitted_atoms &&
            r.initial_J/r.energy_J==s.flight_before && r.final_J/r.energy_J==s.flight_after ||
            throw(ArgumentError("inconsistent D beam endpoints"))
        flight=(Q(r.final_J)-Q(r.initial_J))/Q(r.energy_J)
        transmitted=sum(Q.(r.transmitted_J))/Q(r.energy_J)
    else
        flight=Q(s.flight_after)-Q(s.flight_before)
        transmitted=Q(s.transmitted_atoms)
    end
    lost=Q(s.sol_escape_atoms)+Q(s.wall_escape_atoms)+Q(s.cx_atoms)+transmitted
    if hasproperty(s,:endpoints)
        count(x)=Q(x.density_m3)*Q(x.volume_m3)
        a,b=s.endpoints
        plasma=count(b)-count(a)
        neutral_parts=Q.(b.neutral_atoms).-Q.(a.neutral_atoms)
        neutral=sum(neutral_parts)
    else
        plasma=Q(s.delta_plasma)
        neutral=Q(s.neutral_after)-Q(s.neutral_before)
        neutral_parts=Q[neutral,0,0]
    end
    burn=Q(s.burn_atoms)
    residual=withdrawal-pump-lost-burn-plasma-flight-neutral
    scale=withdrawal+pump+lost+burn+abs(plasma)+abs(flight)+abs(neutral)
    (;withdrawal,pump,lost,flight,plasma,neutral,neutral_parts,burn,residual,
        relative=abs(residual)/max(scale,Q(floatmin(Float64))))
end

function reactor_deuterium_steps(w)
    rows=w.step_observations
    isempty(rows) && throw(ArgumentError("missing deuterium history"))
    reactor_isotope_exhaust(rows)
    card=get(get(w.fuel_input,"drives",Dict()),"atomic_beam",nothing)
    card===nothing && haskey(w.fuel_input,"atomic_beam") &&
        throw(ArgumentError("measured beam has no installation"))
    before=w.initial_moments
    inflight=nothing
    start=w.time_start_s
    same(x,y)=isapprox(x,y;rtol=1e-10,atol=0)
    hasproperty(w,:source_bins) && length(rows)!=length(w.source_bins) &&
        throw(ArgumentError("D burn source clock mismatch"))
    result=map(eachindex(rows)) do i
        r=rows[i]
        dt_s=r.time_end_s-r.time_start_s
        same(start,r.time_start_s) && dt_s>0 || throw(ArgumentError("deuterium clock mismatch"))
        p=r.particle_ports
        cold=p["quasineutral_fuel"][1]
        if card===nothing
            any(k->haskey(p,k) || haskey(r.boundary_J,k),("beam_particles_in","beam_shine_through","beam_ionization")) &&
                throw(ArgumentError("beam port without installed injector"))
            captured=0.
        else
            haskey(p,"beam_particles_in") || throw(ArgumentError("missing installed D beam port"))
            captured=p["beam_particles_in"][1]
        end
        reaction=p["nuclear_release_and_transmutation"]
        burn=-reaction[1]
        isfinite(burn) && burn>=0 && length(reaction)>=2 && same(burn,-reaction[2]) ||
            throw(ArgumentError("different D and T burn in DT source"))
        if hasproperty(r,:shell_observations)
            shells=r.shell_observations
            !isempty(shells) && all(s->hasproperty(s,:neutron_count) && isfinite(s.neutron_count) &&
                s.neutron_count>=0,shells) && same(burn,sum(s.neutron_count for s in shells)) ||
                throw(ArgumentError("D burn differs from shell neutron source"))
        end
        if hasproperty(w,:source_bins)
            bin=w.source_bins[i]
            same(bin.time_start_s,r.time_start_s) && same(bin.time_end_s,r.time_end_s) &&
                same(burn,bin.neutron_count) || throw(ArgumentError("D burn differs from transported neutron source"))
        end
        ion=p["edge_neutral_gas"][1]
        cx=-p["cx_neutrals"][1]
        shell=hasproperty(r,:shell_observations) ? last(r.shell_observations) : nothing
        flight=shell===nothing ? nothing : get(shell,:flight,nothing)
        packet=transmitted=flight_before=flight_after=0.
        raw=(;)
        if flight!==nothing
            card isa AbstractDict && card["energy_J"]>0 || throw(ArgumentError("missing D beam energy"))
            E=card["energy_J"]
            raw=(;beam_meter=(;energy_J=E,incident_J=[flight.incident],transmitted_J=[flight.transmitted],
                initial_J=flight.initial,final_J=flight.final))
            packet=flight.incident/E;transmitted=flight.transmitted/E
            flight_before=flight.initial/E;flight_after=flight.final/E
            same(captured,flight.total/E) && same(packet+flight_before,captured+transmitted+flight_after) &&
                (inflight===nothing || same(inflight,flight_before)) || throw(ArgumentError("inconsistent D flight"))
            inflight=flight_after
        elseif card!==nothing
            !haskey(card,"contract") && inflight===nothing && shell!==nothing && card["energy_J"]>0 &&
                all(s->hasproperty(s,:beam_incident_J) && hasproperty(s,:beam_escape_J),r.shell_observations) ||
                throw(ArgumentError("unresolved D launch inventory"))
            E=card["energy_J"]
            incoming=[s.beam_incident_J for s in r.shell_observations]
            outgoing=[s.beam_escape_J for s in r.shell_observations]
            raw=(;beam_meter=(;energy_J=E,incident_J=incoming,transmitted_J=outgoing,initial_J=0.,final_J=0.))
            packet=sum(incoming)/E
            transmitted=sum(outgoing)/E
            same(packet,captured+transmitted) && same(transmitted*E,-r.boundary_J["beam_shine_through"]) &&
                same(packet*E,sum(card["incident_shell_W"])*rf_exposure(card["schedule"],r.time_start_s,r.time_end_s)) ||
                throw(ArgumentError("instantaneous beam particle history differs from launch"))
        elseif shell!==nothing && any(s->any(k->hasproperty(s,k),(:beam_D,:packets,:beam_incident_J,:beam_escape_J)),r.shell_observations)
            throw(ArgumentError("beam observations without installed injector"))
        end
        neutral=shell===nothing ? nothing : get(shell,:neutral,nothing)
        pump_atoms=r.sol_pumped_atoms[1]
        lost=r.sol_escape_atoms[1]+cx+transmitted
        admitted=ion
        neutral_before=neutral_after=0.
        if neutral!==nothing
            z=neutral[1]
            admitted=z.admitted
            neutral_before=sum(z.before[1:3]);neutral_after=sum(z.after[1:3])
            same(ion,z.ionized) && same(neutral_before+admitted,neutral_after+ion+neutral_swap(z)+z.pump+z.escape) ||
                throw(ArgumentError("inconsistent D neutral exposure"))
            pump_atoms+=z.pump
            lost+=z.escape
        end
        withdrawal_atoms=cold+admitted+packet
        all(x->isfinite(x) && x>=0,(cold,admitted,ion,captured,burn,cx,packet,transmitted,flight_before,
            flight_after,pump_atoms,lost,neutral_before,neutral_after)) || throw(ArgumentError("invalid D meter"))
        state(m,z)=(;density_m3=m["density_m3"][1],volume_m3=m["volume_m3"],neutral_atoms=z)
        endpoints=(state(before,neutral===nothing ? zeros(3) : neutral[1].before[1:3]),
            state(r.inventory,neutral===nothing ? zeros(3) : neutral[1].after[1:3]))
        before=r.inventory
        start=r.time_end_s
        record=(;raw...,dt_s,withdrawal_atoms,pump_atoms,core_atoms=cold,admitted_atoms=admitted,ionized_atoms=ion,
            incident_atoms=packet,captured_atoms=captured,transmitted_atoms=transmitted,
            flight_before,flight_after,neutral_before,neutral_after,endpoints,
            cx_atoms=cx,sol_pump_atoms=r.sol_pumped_atoms[1],sol_escape_atoms=r.sol_escape_atoms[1],
            wall_pump_atoms=neutral===nothing ? 0. : neutral[1].pump,
            wall_escape_atoms=neutral===nothing ? 0. : neutral[1].escape,
            lost_atoms=lost,burn_atoms=burn)
        exact=reactor_d_ports(record)
        merge(record,(;delta_plasma=Float64(exact.plasma),residual_atoms=Float64(exact.residual),
            relative_defect=Float64(exact.relative)))
    end
    same(start,w.time_end_s) || throw(ArgumentError("incomplete D history"))
    result
end

# At fixed T and isothermal efficiency, filling the upstream reserve costs
# kT log(p/p_ref)/eta per atom. Check the original outlet replacement duty
# separately: it can peak before the actual returns, even in a closed cycle.
function valve_compression_budget(pair,temperature,comp,installation)
    comp isa AbstractDict || return nothing
    eta=get(comp,"compressor_efficiency",nothing)
    pref=get(comp,"reference_pressure_Pa",nothing)
    metered=get(comp,"metered_electric_W",nothing)
    vacuum=get(get(installation,"power_services",Dict()),"vacuum_W",nothing)
    all(x->FusionConceptStage01.card_number(x) && x>0,(temperature,eta,pref,metered,vacuum)) && eta<=1 || return nothing
    collector=cold_exhaust_collector(get(installation,"sol_boundary",nothing))
    pump=collector===nothing ? 0. : collector.electric_W
    kT=1.380649e-23*temperature
    d,t=pair
    length(d.rows)==length(t.rows)>0 || throw(ArgumentError("unpaired compression history"))
    steps=map(d.rows,t.rows) do a,b
        a.start_s==b.start_s && a.end_s==b.end_s && a.end_s>a.start_s ||
            throw(ArgumentError("inconsistent compression clocks"))
        work(r)=kT*max(0.,log(r.pressure_upper_Pa)-log(pref))/eta
        supply_J=sum(r.supplied_atoms*work(r) for r in (a,b))
        replacement_J=sum(r.admitted_atoms*work(r) for r in (a,b))
        budget_J=metered*(a.end_s-a.start_s)
        all(x->isfinite(x)&&x>=0,(supply_J,replacement_J,budget_J)) ||
            throw(ArgumentError("invalid compression energy"))
        (;a.start_s,a.end_s,supply_J,replacement_J,budget_J)
    end
    covered=Rational{BigInt}(metered)+Rational{BigInt}(pump)<=Rational{BigInt}(vacuum) &&
        all(r->max(r.supply_J,r.replacement_J)<=r.budget_J,steps)
    (;steps,covered,compressor_W=metered,collector_W=pump,vacuum_W=vacuum,
        supply_upper_J=sum(r.supply_J for r in steps),replacement_upper_J=sum(r.replacement_J for r in steps),
        scope="conditional isothermal reserve charging and separate outlet sizing; fixed vacuum load, not calibrated submeter data")
end

# A passive connection draws from the same installed reserve used by
# the two isotope histories. Do not subtract its internal transfer twice.
function reactor_valve_supply!(evidence,w,config,fuel_trace,warm)
    inventory=get(get(config,"l5_verification",Dict()),"fuel_cycle",Dict())
    spec=get(inventory,"valve_manifold",nothing)
    spec===nothing && return nothing
    spec["model"]=="separate_atomic_apertures" && iszero(w.time_start_s) &&
        fuel_trace!==nothing || throw(ArgumentError("valve manifold requires both installed reserve trajectories from startup"))
    gas=w.fuel_input["drives"]["atomic_gas"]
    temperature=config["dt_fuel"]["inlet_temperature_K"]
    D=inventory["deuterium_supply"]
    model=fuel_trace.model
    ds=reactor_deuterium_steps(w)
    ts=reactor_tritium_steps(w,fuel_trace.breeding)
    reserve_ports=NamedTuple[]
    dr=Plant.deuterium_supply_trajectory(ds,D;reserve_ports)
    tports=NamedTuple[]
    tr=Plant.tritium_driven_trajectory(model,ts;initial_kg=inventory["initial_inventory_kg"],
        initial_pumped_kg=inventory["initial_pumped_kg"],reserve_ports=tports)
    length(tports)==length(reserve_ports) || throw(ArgumentError("missing paired aperture bounds"))
    dr.continuous_supply_established && tr.continuous_supply_established ||
        throw(ArgumentError("total reserves do not sustain the valve history"))
    atom=Plant.TRITIUM_ATOM_KG
    observations=w.step_observations
    length(observations)==length(ts)==length(ds) || throw(ArgumentError("mismatched fuel clocks"))
    function history(i)
        steps=map(eachindex(observations)) do j
            r=observations[j]
            admitted=last(r.shell_observations).neutral[i].admitted
            isapprox(r.time_end_s-r.time_start_s,ts[j].dt_s;rtol=1e-12) &&
                isapprox(ts[j].dt_s,ds[j].dt_s;rtol=1e-12) ||
                throw(ArgumentError("valve and reserve step mismatch"))
            pulse=i==1 ? reserve_ports[j] : tports[j]
            (;start_s=r.time_start_s,end_s=r.time_end_s,admitted,pulse...)
        end
        initial=i==1 ? D["initial_atoms"][3] : inventory["initial_inventory_kg"][5]/atom
        loss=i==1 ? D["permeation_s_inv"][3] : model.permeation_s_inv[5]+log(2.)/model.half_life_s
        mass=i==1 ? 2.01410177812*1.66053906660e-27 : atom
        molecular_valve_trajectory(spec[("D","T")[i]],gas,steps,initial,loss,mass,temperature)
    end
    pair=history.(1:2)
    times=[w.time_start_s;[r.time_end_s for r in observations]]
    drift(a,b)=maximum(abs(x-y)/max(x,y,floatmin(Float64)) for x in a for y in b)
    first_index=warm===nothing ? 1 : only(findall(t->isapprox(t,warm;rtol=1e-12,atol=0),times))
    traces=map(h->vcat([first(h.rows).initial_atoms],[x.final_atoms for x in h.rows]),pair)
    steady=maximum(drift(v[first_index],v[j]) for v in traces for j=first_index:length(times))
    evidence["valve_supply"]=Dict{String,Any}("D"=>Receipts.portable_mhd(pair[1]),
        "T"=>Receipts.portable_mhd(pair[2]),"maximum_steady_drift"=>steady,
        "stock_scope"=>"plenum within isotope reserve; cumulative transfer internal, no additional fuel credit")
    gaps=evidence["steady_gaps"];cycles=evidence["cycle_gaps"]
    reject(msg)=(push!(gaps,msg);push!(cycles,msg))
    steady<=evidence["steady_rtol"] || push!(gaps,"valve plenum drift exceeds steady tolerance")
    all(x.hydraulic_limits for h in pair for x in h.rows) || reject("valve pressure or throughput unresolved")
    pair[1].minimum_upstream_atoms>=D["reserve_floor_atoms"] &&
        pair[2].minimum_upstream_atoms*atom>=model.reserve_floor_kg ||
        reject("upstream reserve floor after valve allocation unresolved")
    for task in reactor_cycle_requests(config)
        periods=FusionConceptStage01.Accounting.cycle_sample_grid(task,times).indexes[get(task,"preheat_cycles",0)+1:end]
        length(periods)>=2 || throw(ArgumentError("missing second valve period"))
        reset=maximum(drift(v[first(ix)],v[last(ix)]) for ix in periods for v in traces)
        phase=maximum(drift(v[a],v[b]) for v in traces for (p,q) in zip(periods,Iterators.drop(periods,1))
            for (a,b) in zip(p,q))
        evidence["valve_supply"]["reset_drift"]=reset
        evidence["valve_supply"]["same_phase_drift"]=phase
        max(reset,phase)<=get(task,"reset_tolerance",1e-3) || push!(cycles,"finite D/T plenum does not reset")
    end
    kn_ok=all(h->h.minimum_knudsen>=10.0,pair)
    contract=get(gas,"contract",Dict())
    wall=map(1:2) do i
        rows=[last(r.shell_observations).neutral[i] for r in observations]
        (;isotope=("D","T")[i],adsorbed_atoms=sum(r.wall_adsorbed for r in rows),
            released_atoms=sum(r.wall_released for r in rows),heat_J=sum(r.wall_J for r in rows),
            initial_atoms=first(rows).before[3],final_atoms=last(rows).after[3])
    end
    wall_ok=get(contract,"wall_s_inv",0.)>0 && get(contract,"return_s_inv",0.)>0 &&
        all(r->r.adsorbed_atoms>0 && r.released_atoms>0 &&
            isapprox(r.initial_atoms+r.adsorbed_atoms,r.final_atoms+r.released_atoms;rtol=1e-10,atol=0),wall)
    evidence["valve_supply"]["wall_exchange"]=Receipts.portable_mhd(wall)
    comp=valve_compression_budget(pair,temperature,get(spec,"compression",nothing),config["l5_verification"])
    comp_ok=comp!==nothing && comp.covered
    if comp!==nothing
        evidence["valve_supply"]["compression_budget"]=Receipts.portable_mhd(comp)
    end
    evidence["valve_supply"]["molecular_regime_verified"]=kn_ok
    evidence["valve_supply"]["wall_exchange_verified"]=wall_ok
    evidence["valve_supply"]["compression_metered"]=comp_ok
    evidence["valve_supply"]["compression_work_upper_J"]=comp===nothing ? "unmeasured" : comp.supply_upper_J
    evidence["valve_supply"]["compression_power_upper_W"]=comp===nothing ? "unmeasured" : comp.supply_upper_J/w.duration_s
    evidence["valve_supply"]["metered_compression_W"]=comp===nothing ? "unmeasured" : comp.compressor_W
    (kn_ok && wall_ok && comp_ok) ||
        reject("valve installation lacks resolved molecular regime, wall exchange and upstream compression metering")
    pair
end

# A large precursor stock can hide a whole period's throughput. Integrating
# dX=P-(1/tauX+kX)X, dY=X/tauX-(1/tauY+kY)Y over a repeating
# history fixes the two transfers without choosing the initial inventories.
# Use the original separate ports before rounding large sums. The phase
# trajectory, startup, and instantaneous floor remain independent requirements.
function reactor_deuterium_balance(steps,trace,installation,span)
    !isempty(span) && first(span)>=1 && last(span)<=length(steps)==length(trace.states) ||
        throw(ArgumentError("empty or inconsistent D observation"))
    Q=Rational{BigInt}
    q(x)=convert(Q,x)
    t=zero(Q)
    withdrawal=pumped=escaped=burn=passed=returned=leak=t
    changes=zeros(Q,3)
    plasma=flight=neutral=zero(Q)
    neutral_parts=zeros(Q,3)
    peak=zero(Q)
    function normchange()
        flows=(max(pumped,passed),max(passed,returned),withdrawal)
        maximum(abs(changes[i])/max(q(floatmin(Float64)),flows[i]) for i in 1:3)
    end
    for i in span
        s=steps[i]
        r=trace.states[i]
        t+=q(s.dt_s)
        ports=reactor_d_ports(s)
        withdrawal+=ports.withdrawal
        pumped+=ports.pump
        plasma+=ports.plasma
        neutral+=ports.neutral
        neutral_parts.+=ports.neutral_parts
        flight+=ports.flight
        escaped+=ports.lost
        burn+=ports.burn
        passed+=q(r.exhaust_to_processing_atoms)
        returned+=q(r.processing_to_reserve_atoms)
        leak+=q(r.permeated_atoms)
        changes.+=q.(r.change_atoms)
        peak=max(peak,normchange())
    end
    k=q.(installation["permeation_s_inv"])
    tau=q.(installation["residence_s"])
    external=t*q(installation["external_feed_atoms_s"])
    transfer=pumped/(1+k[1]*tau[1])
    delivered=transfer/(1+k[2]*tau[2])
    floor=t*k[3]*q(installation["reserve_floor_atoms"])
    # Independently require the plasma, valves and in-flight stores to
    # repeat. Their draw cannot pay the burn or the measured escape.
    margin=external+delivered-withdrawal-floor
    system=external-(pumped-delivered)-escaped-burn-floor
    # A lossless reserve has no sink for sustained excess purchases.
    unallocated=withdrawal-pumped-escaped-burn
    stores_repeat=all(iszero,(unallocated,plasma,flight,neutral_parts...))
    mean_possible=margin>=0 && system>=0 && (!iszero(k[3]) || iszero(margin)) && stores_repeat
    (;duration_s=Float64(t),withdrawal_atoms=Float64(withdrawal),pumped_atoms=Float64(pumped),
        escape_atoms=Float64(escaped),burn_atoms=Float64(burn),external_atoms=Float64(external),
        measured_transfer_atoms=Float64(passed),measured_return_atoms=Float64(returned),
        measured_permeation_atoms=Float64(leak),changes_atoms=Float64.(changes),
        measured_total_change_atoms=Float64(external+pumped-withdrawal-leak),
        periodic_transfer_atoms=Float64(transfer),periodic_return_atoms=Float64(delivered),
        reserve_floor_loss_atoms=Float64(floor),reserve_margin_atoms=Float64(margin),
        system_margin_atoms=Float64(system),unallocated_atoms=Float64(unallocated),mean_possible,
        plasma_change_atoms=Float64(plasma),flight_change_atoms=Float64(flight),neutral_change_atoms=Float64(neutral),
        neutral_components_change_atoms=Float64.(neutral_parts),
        unresolved_atoms=Float64(unallocated-plasma-flight-neutral),stores_repeat,
        maximum_prefix_drift=Float64(peak),terminal_drift=Float64(normchange()))
end

function reactor_deuterium_supply!(evidence,w,config,warm)
    steady=evidence["steady_gaps"]
    cycles=evidence["cycle_gaps"]
    reject(reason)=(push!(steady,reason);push!(cycles,reason))
    steps=reactor_deuterium_steps(w)
    ports=reactor_d_ports.(steps)
    total(k)=Float64(sum(getproperty(s,k) for s in ports))
    supply=Dict{String,Any}("steps"=>Receipts.portable_mhd(steps),
        "total_withdrawal_atoms"=>total(:withdrawal),"total_pumped_atoms"=>total(:pump),
        "total_escape_atoms"=>total(:lost),"total_burn_atoms"=>total(:burn),
        "total_plasma_change_atoms"=>total(:plasma),
        "absolute_residual_atoms"=>Float64(sum(abs(s.residual) for s in ports)),
        "maximum_relative_defect"=>maximum(s.relative_defect for s in steps))
    evidence["deuterium_supply"]=supply
    supply["maximum_relative_defect"]<1e-6 || reject("D plasma and injector history do not balance")
    fuel=get(get(config,"l5_verification",Dict()),"fuel_cycle",Dict())
    installed=get(fuel,"deuterium_supply",nothing)
    installed===nothing && (reject("missing installed D reserve and processing history");return)
    tr=Plant.deuterium_supply_trajectory(steps,installed)
    supply["inventory"]=Receipts.portable_mhd(tr)
    tr.continuous_supply_established || reject("D reserve cannot sustain the measured withdrawals")
    times=[w.time_start_s;[r.time_end_s for r in w.step_observations]]
    initial=installed["initial_atoms"]
    states=[Float64.(initial),[r.inventory_atoms for r in tr.states]...]
    rel(a,b)=abs(a-b)/max(abs(a),abs(b),floatmin(Float64))
    function drift(a,b)
        change=sum(tr.states[j].change_atoms for j in a:b-1)
        supplied=sum(steps[j].withdrawal_atoms for j in a:b-1)
        max(maximum(rel.(states[a],states[b])),abs(change[3])/max(supplied,floatmin(Float64)))
    end
    first_step=warm===nothing ? 1 : only(findall(t->isapprox(t,warm;rtol=1e-12,atol=0),times))
    defect=draw=supplied_total=0.
    for j in first_step:length(steps)
        draw+=tr.states[j].change_atoms[3]
        supplied_total+=steps[j].withdrawal_atoms
        defect=max(defect,maximum(rel.(states[first_step],states[j+1])),
            abs(draw)/max(supplied_total,floatmin(Float64)))
    end
    balance(span)=reactor_deuterium_balance(steps,tr,installed,span)
    full=balance(first_step:length(steps))
    supply["observation_balance"]=Receipts.portable_mhd(full)
    full.mean_possible || reject("D throughput cannot sustain the observation without changing stocks")
    defect=max(defect,full.maximum_prefix_drift)
    supply["observation_maximum_drift"]=defect
    defect<=evidence["steady_rtol"] || push!(steady,"D exhaust, processing or reserve drift")
    times[end]-times[first_step]>=maximum(installed["residence_s"]) ||
        push!(steady,"steady measurement shorter than D processing residence")
    requests=reactor_cycle_requests(config)
    isempty(requests) && return
    task=first(requests)
    grid=FusionConceptStage01.Accounting.cycle_sample_grid(task,times)
    periods=grid.indexes[get(task,"preheat_cycles",0)+1:end]
    length(periods)>=2 || throw(ArgumentError("missing second D period"))
    balances=[balance(first(ix):last(ix)-1) for ix in periods]
    supply["period_balances"]=Receipts.portable_mhd(balances)
    all(r->r.mean_possible,balances) || push!(cycles,"D period flows cannot sustain repeat operation")
    errors=[max(drift(first(ix),last(ix)),r.terminal_drift) for (ix,r) in zip(periods,balances)]
    phase=maximum(maximum(rel.(states[a],states[b])) for (p,q) in zip(periods,Iterators.drop(periods,1))
        for (a,b) in zip(p,q))
    supply["reset_defects"]=errors
    supply["same_phase_defect"]=phase
    max(maximum(errors),phase,full.terminal_drift)<=get(task,"reset_tolerance",1e-3) ||
        push!(cycles,"D stores or throughput do not reset")
end

# Use the measured D-T source and the same shell-specific neutron response
# that drove this plant. A lumped source has only the mean response.
function reactor_tritium_steps(w,breeding)
    rows=w.step_observations
    !isempty(rows) && length(rows)==length(w.source_bins) ||
        throw(ArgumentError("a tritium trajectory needs one source bin per step"))
    residuals=reactor_window_residuals(w)
    haskey(residuals,"gap") && throw(ArgumentError(residuals["gap"]))
    same(a,b)=isapprox(a,b;rtol=1e-12,atol=0)
    ionized=reactor_ionized_edge_feed(w)
    rates=map(eachindex(rows)) do i
        r=rows[i];b=w.source_bins[i]
        ports=r.particle_ports
        count(k)=ports[k][2]
        same(b.time_start_s,r.time_start_s) && same(b.time_end_s,r.time_end_s) &&
            same(-count("nuclear_release_and_transmutation"),b.neutron_count) ||
            throw(ArgumentError("misaligned burn, neutron and fuel time bins"))
        pump=r.pumped_tritium_atoms;escape=r.escaped_tritium_atoms
        same(pump+escape,-count("neutral_pump")) ||
            throw(ArgumentError("time-resolved pump and cold escape differ from the tritium port"))
        core=count("quasineutral_fuel");edge=count("edge_neutral_gas");cx=-count("cx_neutrals")
        all(v->isfinite(v) && v>=0,(core,edge,cx,pump,escape,b.neutron_count)) ||
            throw(ArgumentError("inconsistent signed tritium flows"))
        if ionized
            cost=w.fuel_input["electron_ionization_J_per_pair"]
            ions=sum(r.particle_ports["edge_neutral_gas"][1:2])
            isapprox(-get(r.boundary_J,"external_SOL_ionization",NaN),ions*cost/2;rtol=1e-10,atol=0) ||
                throw(ArgumentError("atomic gas ionization differs within a tritium step"))
        end
        born=if breeding===nothing
            nothing
        elseif hasproperty(r,:shell_observations)
            weights=[s.neutron_count for s in r.shell_observations]
            length(weights)==length(breeding.shells) && same(sum(weights),b.neutron_count) ||
                throw(ArgumentError("tritium source and transport partitions differ"))
            timed=get(breeding,:timed_response,nothing)
            timed===nothing ? dot(weights,breeding.shells) :
                sum((weights[j]*timed[i][j].mean[get(breeding,:fuel_index,7)] for j in eachindex(weights) if weights[j]>0);init=0.)
        else
            breeding.mean*b.neutron_count
        end
        dt=w.integration_step_s
        neutral=hasproperty(r,:shell_observations) ? get(last(r.shell_observations),:neutral,nothing) : nothing
        extra=ionized ? (;pulsed_inlet=true) : (;)
        if neutral!==nothing
            z=neutral[2]
            pump+=z.pump
            escape+=z.escape
            edge+=neutral_swap(z)
            extra=(;cx_net_ions_s=neutral_swap(z)/dt,neutral_before=sum(z.before[1:3]),neutral_after=sum(z.after[1:3]),
                neutral_storage_s=(z.admitted-z.ionized-neutral_swap(z)-z.pump-z.escape)/dt,
                neutral_bypass_s=(z.pump+z.escape)/dt)
        end
        birth=born===nothing ? (;) : (;bred_s=born/dt)
        counts=(;feed_s=[core,neutral===nothing ? edge : neutral[2].admitted],
            pumped_s=[r.pumped_tritium_atoms,neutral===nothing ? 0. : neutral[2].pump],
            escape_s=[r.escaped_tritium_atoms,neutral===nothing ? 0. : neutral[2].escape,cx],
            burn_s=[b.neutron_count])
        if neutral!==nothing
            z=neutral[2]
            counts=merge(counts,(;neutral_before=z.before[1:3],neutral_after=z.after[1:3],
                neutral_storage_s=[z.admitted,z.ionized,get(z,:cx_gain,0.),get(z,:cx_donor,0.),z.pump,z.escape]))
        end
        (;dt_s=dt,port_atoms=counts,feed_s=(core+(neutral===nothing ? edge : neutral[2].admitted))/dt,
            pumped_s=pump/dt,escape_s=(escape+cx)/dt,cx_s=cx/dt,
            sol_pump_s=r.pumped_tritium_atoms/dt,sol_escape_s=r.escaped_tritium_atoms/dt,
            wall_pump_s=neutral===nothing ? 0. : neutral[2].pump/dt,
            wall_escape_s=neutral===nothing ? 0. : neutral[2].escape/dt,
            burn_s=b.neutron_count/dt,birth...,core_feed_s=(ionized ? core+edge : core)/dt,extra...)
    end
    total(k)=sum(r.dt_s*getproperty(r,k) for r in rates)
    source=reactor_burn_plant_source(w)
    for (key,expected) in ((:core_feed_s,source.core_feed_atoms_s),(:feed_s,get(source,:reserve_feed_atoms_s,source.injected_tritium_atoms_s)),(:burn_s,source.burn_atoms_s),
            (:pumped_s,source.pumped_tritium_atoms_s),(:escape_s,source.escaped_cold_tritium_atoms_s+source.charge_exchange_tritium_atoms_s))
        same(total(key),w.duration_s*expected) || throw(ArgumentError("tritium integral mismatch for $key"))
    end
    breeding===nothing || same(total(:bred_s),w.duration_s*(breeding.mean*source.burn_atoms_s)) ||
        throw(ArgumentError("tritium integral mismatch for bred_s"))
    rates
end

# Apply the measured step response when available. The fallback shell
# response is reused in time, never counted as new independent samples.
function tritium_sampling_sensitivity(w,rates,model,breeding;initial_kg,initial_pumped_kg)
    unavailable(reason)=Dict("status"=>"unavailable","reason"=>reason)
    hasproperty(breeding,:shell_errors) && hasproperty(breeding,:standard_error) ||
        return unavailable("missing transport standard errors")
    err=breeding.shell_errors
    length(err)==length(breeding.shells) && !isempty(err) &&
        all(x->isfinite(x) && x>=0,(err...,breeding.standard_error)) ||
        throw(ArgumentError("invalid tritium response sampling errors"))
    spread=map(eachindex(rates)) do i
        row=w.step_observations[i]
        if hasproperty(row,:shell_observations)
            source=[s.neutron_count for s in row.shell_observations]./rates[i].dt_s
            length(source)==length(err) || throw(ArgumentError("unmatched sampling response grid"))
            timed=get(breeding,:timed_response,nothing)
            timed===nothing ? 3dot(source,err) :
                3sum((source[j]*timed[i][j].standard_error[get(breeding,:fuel_index,7)] for j in eachindex(source) if source[j]>0);init=0.)
        else
            3rates[i].burn_s*breeding.standard_error
        end
    end
    any(i->rates[i].bred_s<spread[i],eachindex(rates)) &&
        return unavailable("three-standard-error sampling sensitivity extends below zero breeding")
    records=map((-1,1)) do sign
        shifted=[merge(r,(;bred_s=r.bred_s+sign*spread[i])) for (i,r) in pairs(rates)]
        Plant.tritium_driven_trajectory(model,shifted;initial_kg,initial_pumped_kg)
    end
    lower,upper=records
    Dict("status"=>"computed","scope"=>"simultaneous shell shifts by three sampling errors, model bias unbounded",
        "continuous_reserve_lower_kg"=>lower.continuous_reserve_lower_kg,
        "continuous_supply_established"=>lower.continuous_supply_established,
        "maximum_atomic_relative_defect"=>max(lower.maximum_atomic_relative_defect,upper.maximum_atomic_relative_defect),
        "lower_bred_atoms_s"=>[r.bred_s-spread[i] for (i,r) in pairs(rates)],
        "upper_bred_atoms_s"=>[r.bred_s+spread[i] for (i,r) in pairs(rates)],
        "lower_reserve_kg"=>[r.inventory_kg[5] for r in lower.states],
        "upper_reserve_kg"=>[r.inventory_kg[5] for r in upper.states])
end

function breeding_response_scope(b)
    scope=Dict{String,Any}("geometry_sha256"=>b.geometry_sha256,"spectrum_resolved"=>b.spectrum_resolved,
        "mean_neutron_energy_eV"=>b.mean_neutron_energy_eV,"source_rates_s"=>b.rates_s,
        "response"=>"tritium atoms per neutron by emitting shell then source mean",
        "nominal_tbr"=>[b.shells;b.mean])
    hasproperty(b,:source_partition) && (scope["source_partition"]=b.source_partition)
    hasproperty(b,:shell_energies_eV) && (scope["shell_neutron_energies_eV"]=b.shell_energies_eV)
    if get(b,:timed_response,nothing)!==nothing
        scope["response"]="tritons per birth by active step, shell and group, followed by shell means and source mean"
        scope["nominal_tbr"]=[[z.tritons_per_birth for z in b.spectral_records];b.shells;b.mean]
        scope["time_strata"]=[Dict("step"=>z.step,"shell"=>z.shell,"group"=>z.group,
            "start_s"=>z.time_start_s,"end_s"=>z.time_end_s,"rate_s"=>z.source_rate_s,"energy_eV"=>z.source_energy_eV,"tritons_per_birth"=>z.tritons_per_birth)
            for z in b.spectral_records]
    end
    scope
end

# A seed can contribute to many steps. Sum its neutron weights first,
# then form the score mean and the sampling variance of independent seeds.
function breeding_spectral_responses(b,nodes)
    strata=b.spectral_records
    !isempty(strata) && !isempty(nodes) && allunique(r["seed"] for r in nodes) ||
        throw(ArgumentError("empty or repeated nuclear sensitivity history"))
    same(x,y)=FusionConceptStage01.card_number(x) && FusionConceptStage01.card_number(y) &&
        isapprox(x,y;rtol=1e-12,atol=0)
    ix=Dict(r["seed"]=>i for (i,r) in pairs(nodes))
    partition=b.source_partition
    template=first(nodes)["responses"]
    !isempty(template) && allunique((t["isotope"],t["mt"]) for t in template) ||
        throw(ArgumentError("duplicate or absent nuclear sensitivity channels"))
    for r in nodes
        r["geometry_sha256"]==b.geometry_sha256 && r["observable"]==partition["observable"] &&
            r["blanket_regions"]==partition["regions"] && length(r["responses"])==length(template) ||
            throw(ArgumentError("inconsistent nuclear sensitivity geometry or receiver"))
        for (v,t) in zip(r["responses"],template)
            all(v[k]==t[k] for k in ("isotope","mt","members","edges")) &&
                length(v["derivative"])==length(v["derivative_se"])==length(t["edges"])-1 &&
                all(FusionConceptStage01.card_number,v["derivative"]) &&
                all(x->FusionConceptStage01.card_number(x) && x>=0,v["derivative_se"]) &&
                v["uncovered_segments"] isa Integer && v["uncovered_segments"]>=0 ||
                throw(ArgumentError("mismatched sensitivity groups or errors"))
        end
    end
    weights=zeros(length(nodes),length(strata))
    for (j,z) in pairs(strata)
        z.neutron_count>0 && !isempty(z.basis) && allunique(v.seed for v in z.basis) ||
            throw(ArgumentError("missing or repeated stratum basis"))
        for v in z.basis
            i=get(ix,v.seed,0)
            i>0 || throw(ArgumentError("missing sensitivity history"))
            r=nodes[i]
            v.histories==r["histories"] && z.shell==r["shell"] && z.group==r["group"] &&
                same(v.energy_eV,r["energy"]) && same(v.blanket_lithium_per_birth,r["tbr"]) &&
                same(v.blanket_sampling_error,r["sampling_se"]) && same(v.tritons_per_birth,r["nuclear_tbr"]) &&
                0<v.weight<=1 || throw(ArgumentError("different source, sample or observable in sensitivity history"))
            weights[i,j]=v.weight*z.neutron_count
        end
        same(sum(view(weights,:,j)),z.neutron_count) || throw(ArgumentError("incomplete sensitivity weights"))
    end
    all(>(0),sum(weights;dims=2)) || throw(ArgumentError("unmatched sensitivity history"))
    function combine(cols,nominal)
        w=vec(sum(view(weights,:,cols);dims=2))
        any(>(0),w) || throw(ArgumentError("unresolved nuclear response"))
        w./=sum(w)
        ids=findall(>(0),w)
        mean=sum(w[i]*nodes[i]["tbr"] for i in ids)
        same(mean,nominal) || throw(ArgumentError("sensitivity weights do not match measured production"))
        se=sqrt(sum((w[i]*nodes[i]["sampling_se"])^2 for i in ids))
        groups=map(eachindex(template)) do k
            v(i)=nodes[i]["responses"][k]
            derivative=sum(w[i].*v(i)["derivative"] for i in ids)
            derivative_se=sqrt.(sum((w[i].*v(i)["derivative_se"]).^2 for i in ids))
            merge(Dict(t=>template[k][t] for t in ("isotope","mt","members","edges")),
                Dict("derivative"=>derivative,"derivative_se"=>derivative_se,
                    "uncovered_segments"=>sum(v(i)["uncovered_segments"] for i in ids),
                    "uncovered_derivative"=>sum(w[i]*v(i)["uncovered_derivative"] for i in ids)))
        end
        Dict("geometry_sha256"=>b.geometry_sha256,"observable"=>partition["observable"],
            "blanket_regions"=>partition["regions"],"tbr"=>mean,"sampling_se"=>se,
            "responses"=>groups,"seeds"=>[nodes[i]["seed"] for i in ids],"weights"=>w[ids])
    end
    out=[combine(j:j,z.tritons_per_birth) for (j,z) in pairs(strata)]
    for i in eachindex(b.shells)
        push!(out,combine(findall(z->z.shell==i,strata),b.shells[i]))
    end
    push!(out,combine(eachindex(strata),b.mean))
    out
end

function breeding_response_bound(b,c)
    scope=breeding_response_scope(b)
    key=FusionConceptStage01.discovery_contract_digest(scope)
    # Half-step and full-step sources have different spectra. Do not
    # transfer a holdout or sensitivity matrix between these scopes.
    if c isa AbstractDict && haskey(c,"by_scope")
        tables=c["by_scope"]
        tables isa AbstractDict && haskey(tables,key) || throw(ArgumentError("unmatched spectral uncertainty scope"))
        c=tables[key]
    end
    c isa AbstractDict && get(c,"spectrum_geometry_id",nothing)==key &&
        get(c,"holdout_scope_sha256",nothing)==key ||
        throw(ArgumentError("breeding covariance or holdout response scope differs"))
    lineage=FusionConceptStage01.validation_lineage(c,get(c,"validation_table",nothing),get(c,"validation_source",nothing))
    get(c,"data_source",nothing) in lineage.calibration_tables ||
        throw(ArgumentError("missing nuclear data lineage"))
    bound=Plant.breeding_systematic_bound(c,scope["nominal_tbr"])
    # Optional nuclear-data response is a floor, never a replacement
    # for the same-spectrum independent bias and lineage checks above.
    if haskey(c,"mf33")
        extra=c["mf33"]
        derived=haskey(extra,"basis_responses")
        extra["scope_sha256"]==key && xor(derived,haskey(extra,"responses")) ||
            throw(ArgumentError("wrong group sensitivity support"))
        rows=derived ? breeding_spectral_responses(b,extra["basis_responses"]) : extra["responses"]
        length(rows)==length(bound) || throw(ArgumentError("incomplete group sensitivity support"))
        for (i,row) in enumerate(rows)
            row["geometry_sha256"]==scope["geometry_sha256"] &&
                (derived ? isapprox(row["tbr"],scope["nominal_tbr"][i];rtol=1e-12,atol=0.) :
                 row["tbr"]==scope["nominal_tbr"][i]) || throw(ArgumentError("mismatched breeding response"))
            if haskey(scope,"source_partition")
                partition=scope["source_partition"]
                get(row,"observable",nothing)==partition["observable"] &&
                    get(row,"blanket_regions",nothing)==partition["regions"] ||
                    throw(ArgumentError("group sensitivity uses a different tritium receiver"))
            end
            all(r->get(r,"uncovered_segments",nothing)==0,row["responses"]) ||
                throw(ArgumentError("production spectrum exceeds evaluated covariance support"))
            reactions=[(;isotope=r["isotope"],mt=r["mt"],members=get(r,"members",[r["mt"]]),edges=r["edges"],
                derivative=r["derivative"],derivative_se=r["derivative_se"]) for r in row["responses"]]
            response=(;responses=reactions,tbr=row["tbr"],sampling_se=row["sampling_se"])
            group=Plant.grouped_breeding_band(response,extra["blocks"];burn_s=1.,extraction_efficiency=1.)
            bound[i]=max(bound[i],group.covariance+group.jacobian+c["absolute_bias_bound"][i])
        end
    end
    (;scope,key,lineage,bound)
end

function joint_breeding_audit(w,task,model,b,sampling,c,inventory)
    (;scope,key,bound)=breeding_response_bound(b,c)
    get(sampling,"status",nothing)=="computed" || throw(ArgumentError("unresolved breeding sampling error"))
    rates=reactor_tritium_steps(w,b)
    records=get(b,:spectral_records,nothing)
    spectral=zeros(length(rates))
    if records!==nothing
        for (j,z) in pairs(records)
            spectral[z.step]+=z.source_rate_s*bound[j]
        end
    end
    lower=map(eachindex(rates)) do i
        row=w.step_observations[i]
        r=rates[i]
        delta=if hasproperty(row,:shell_observations)
            weights=[s.neutron_count for s in row.shell_observations]
            shell=dot(weights,view(bound,length(bound)-length(weights):length(bound)-1))/r.dt_s
            records===nothing ? shell : max(shell,spectral[i],last(bound)*r.burn_s)
        else
            r.burn_s*last(bound)
        end
        bred=sampling["lower_bred_atoms_s"][i]-delta
        0<=bred<=r.bred_s || throw(ArgumentError("invalid joint lower breeding rate"))
        merge(r,(;bred_s=bred))
    end
    grid=FusionConceptStage01.Accounting.cycle_sample_grid(task,
        [w.time_start_s;[r.time_end_s for r in w.step_observations]])
    observed=FusionConceptStage01.Accounting.first_observed_cycle(task)
    periodic=[Plant.tritium_periodic_phase(model,view(lower,first(ix):last(ix)-1)) for ix in grid.indexes[observed:end]]
    tr=Plant.tritium_driven_trajectory(model,lower;initial_kg=inventory["initial_inventory_kg"],
        initial_pumped_kg=inventory["initial_pumped_kg"])
    feasible=all(m->m.established && (records===nothing || min(minimum(m.minimum_sampled_kg),
        m.minimum_pumped_kg,m.continuous_reserve_lower_kg)>0),periodic) && tr.sampled_supply_feasible &&
        tr.continuous_supply_established && tr.maximum_atomic_relative_defect<1e-12
    # Symmetric support around nominal, integrated on the original step clock.
    upper=[sum((2rates[i].bred_s-lower[i].bred_s)*rates[i].dt_s
        for i in first(ix):last(ix)-1) for ix in grid.indexes]
    Dict("response_scope"=>scope,"spectrum_geometry_id"=>key,
        "coverage"=>"linearized covariance ellipsoid plus absolute bias and simultaneous sampling shifts",
        "upper_bred_atoms_by_period"=>upper,"systematic_tbr_bound"=>bound,"lower_bred_atoms_s"=>[r.bred_s for r in lower],
        "continuous_reserve_lower_kg"=>tr.continuous_reserve_lower_kg,
        "observation_supply_interval"=>Receipts.portable_mhd(Plant.tritium_supply_interval(model,
            view(lower,first(grid.indexes[1+get(task,"preheat_cycles",0)]):length(lower)))),
        "minimum_period_surplus_kg_s"=>minimum(m.avg.reserve_floor_surplus_kg_s for m in periodic),
        "periodic_phase_inventory"=>Receipts.portable_mhd(periodic),
        "continuous_supply_established"=>feasible,"experimental_calibration_status"=>"unverified")
end

function reactor_tritium_cycle_audit(w,task,model,breeding;initial_kg,initial_pumped_kg)
    rates=reactor_tritium_steps(w,breeding)
    times=[w.time_start_s;[r.time_end_s for r in w.step_observations]]
    grid=FusionConceptStage01.Accounting.cycle_sample_grid(task,times)
    tol=get(task,"reset_tolerance",1e-3)
    FusionConceptStage01.card_number(tol) && 0<tol<=1e-2 || throw(ArgumentError("invalid cycle tolerance"))
    warm=preheat_boundary(task)
    handoff=nothing
    function overlap(i,before,operator,after)
        isapprox(times[i],warm;rtol=1e-12,atol=0) || return
        state,handoff=restore_preheat("fuel",times[i],rates[i].dt_s,before)
        restored=operator*state
        preheat_overlap!(handoff,after,restored)
        handoff["read_existing"] ? restored : after
    end
    trajectory=Plant.tritium_driven_trajectory(model,rates;initial_kg,initial_pumped_kg,
        resume=warm===nothing ? nothing : overlap)
    actual=[w.initial_moments;[r.inventory for r in w.step_observations]]
    plasma=[m["volume_m3"]*m["density_m3"][2]*Plant.TRITIUM_ATOM_KG for m in actual]
    pools=reduce(hcat,[[vcat(initial_kg,initial_pumped_kg)];[vcat(r.inventory_kg,r.pumped_kg) for r in trajectory.states]])
    relative(a,b)=abs(a-b)/max(abs(a),abs(b),floatmin(Float64))
    discrepancy=maximum(relative(plasma[i],pools[1,i]) for i in eachindex(times))
    # Compare the instantaneous plasma throughput against the independently
    # declared residence. Subtract only gas that bypasses all plasma shells.
    throughput_error=maximum(eachindex(rates)) do i
        r=rates[i]
        throughput=r.burn_s+r.pumped_s+r.escape_s-get(r,:neutral_bypass_s,r.feed_s-r.core_feed_s)
        predicted=(plasma[i]+plasma[i+1])/(2*model.residence_s[1]*Plant.TRITIUM_ATOM_KG)
        relative(throughput,predicted)
    end
    first_measured=FusionConceptStage01.Accounting.first_observed_cycle(task)
    first_cycle=grid.indexes[first_measured]
    cut=first(first_cycle)
    scales=max.(vec(maximum(abs,view(pools,:,cut:size(pools,2));dims=2)),floatmin(Float64))
    rate_keys=[k for k in keys(first(rates)) if k!=:dt_s && (v=getproperty(first(rates),k); v isa Real && !(v isa Bool))]
    observed=reduce(hcat,[Float64[getproperty(r,k) for k in rate_keys] for r in rates])
    flow_scales=max.(vec(maximum(abs,view(observed,:,cut:size(observed,2));dims=2)),floatmin(Float64))
    periodic=map(grid.indexes[first_measured:end]) do indexes
        Plant.tritium_periodic_phase(model,view(rates,first(indexes):last(indexes)-1))
    end
    state_error=rate_error=reserve_error=0.
    phases=Dict{String,Any}[]
    for (cycle,indexes) in pairs(grid.indexes)
        indexes.-first(indexes)==first_cycle.-first(first_cycle) ||
            throw(ArgumentError("fuel phase grids differ"))
        if cycle>=first_measured
            for (a,b) in zip(first(first_cycle):last(first_cycle),first(indexes):last(indexes))
                state_error=max(state_error,maximum(abs.(pools[:,b].-pools[:,a])./scales))
                b==last(indexes) && continue
                rate_error=max(rate_error,maximum(abs.(observed[:,b].-observed[:,a])./flow_scales))
            end
            state_error=max(state_error,maximum(abs.(pools[:,last(indexes)].-pools[:,first(indexes)])./scales))
            if hasproperty(first(rates),:neutral_before)
                left=rates[first(indexes)].neutral_before
                right=rates[last(indexes)-1].neutral_after
                state_error=max(state_error,relative(left,right))
            end
        end
        supplied=0.
        for j in 1:4
            a=indexes[j];b=indexes[j+1]
            atoms(k)=sum(getproperty(rates[i],k)*rates[i].dt_s for i in a:b-1)
            supplied+=atoms(:feed_s)
            push!(phases,Dict("cycle"=>cycle,"phase"=>grid.names[j],"start_s"=>times[a],"end_s"=>times[b],
                "reserve_change_kg"=>sum(trajectory.states[i].reserve_change_kg for i in a:b-1),
                "initial_pools_kg"=>pools[1:6,a],"initial_pumped_in_exhaust_kg"=>pools[7,a],
                "exhaust_to_processing_kg"=>sum(trajectory.states[i].exhaust_to_processing_kg for i in a:b-1),
                "processing_to_reserve_kg"=>sum(trajectory.states[i].processing_to_reserve_kg for i in a:b-1),
                "pools_kg"=>pools[1:6,b],"pumped_in_exhaust_kg"=>pools[7,b],
                "feed_atoms"=>atoms(:feed_s),"pumped_atoms"=>atoms(:pumped_s),"lost_atoms"=>atoms(:escape_s),
                "burned_atoms"=>atoms(:burn_s),"bred_atoms"=>atoms(:bred_s)))
        end
        # Compare reserve depletion with the fuel actually used. Large stores
        # cannot mask a deficit that is large relative to one operating cycle.
        draw=abs(sum(trajectory.states[i].reserve_change_kg for i in first(indexes):last(indexes)-1))
        cycle>=first_measured && (reserve_error=max(reserve_error,draw/max(Plant.TRITIUM_ATOM_KG*supplied,floatmin(Float64))))
    end
    worst=maximum((discrepancy,throughput_error,state_error,rate_error,reserve_error))
    sensitivity=tritium_sampling_sensitivity(w,rates,model,breeding;initial_kg,initial_pumped_kg)
    met=all(q->q.established,periodic) &&
        trajectory.sampled_supply_feasible && trajectory.continuous_supply_established &&
        trajectory.maximum_atomic_relative_defect<1e-12 && worst<=tol
    result=Dict{String,Any}("status"=>met ? "computed" : "not_met","scope"=>"sampled six-pool response to measured isotope ports and fixed neutron response",
        "compartments"=>collect(string.(Plant.TRITIUM_COMPARTMENTS)),"initial_kg"=>initial_kg,
        "first_observed_cycle"=>first_measured,"required_periodic_means"=>Receipts.portable_mhd([m.avg for m in periodic]),
        "observation_supply_interval"=>Receipts.portable_mhd(Plant.tritium_supply_interval(model,
            view(rates,first(grid.indexes[1+get(task,"preheat_cycles",0)]):length(rates)))),
        "periodic_phase_inventory"=>Receipts.portable_mhd(periodic),
        "initial_pumped_kg"=>initial_pumped_kg,"minimum_sampled_reserve_kg"=>trajectory.minimum_sampled_reserve_kg,
        "continuous_reserve_lower_kg"=>trajectory.continuous_reserve_lower_kg,
        "continuous_supply_established"=>trajectory.continuous_supply_established,"breeding_sensitivity"=>sensitivity,
        "maximum_atomic_relative_defect"=>trajectory.maximum_atomic_relative_defect,"reset_tolerance"=>tol,
        "plasma_projection_error"=>discrepancy,"residence_error"=>throughput_error,"state_defect"=>state_error,
        "flow_defect"=>rate_error,"reserve_throughput_defect"=>reserve_error,"phases"=>phases)
    if first_measured>=2 && length(grid.indexes)>=first_measured+1 && haskey(sensitivity,"lower_bred_atoms_s")
        compare=Plant.tritium_common_handoff(model,rates,sensitivity["lower_bred_atoms_s"],grid.indexes,first_measured-1)
        result["sampling_handoff"]=Receipts.portable_mhd(compare)
    end
    if get(breeding,:timed_response,nothing)!==nothing
        result["scope"]="six-pool replay with measured per-step D/T exhaust and energy-group MC breeding"
    end
    if handoff!==nothing
        result["preheat"]=handoff
        result["rates"]=Receipts.portable_mhd(rates)
    end
    result
end

# Reconcile four separately integrated records before reporting any
# cycle totals. Reintegrating just the global averages could hide a phase
# shift, or count a charge to one inventory as free generation in another.
function reactor_phase_meters(evidence,services)
    kinetic,thermal,fuel,field=(evidence[k]["phases"] for k in
        ("kinetic_cycle","thermal_cycle","tritium_cycle","hybrid_cycle"))
    n=length(kinetic)
    n>=8 && iszero(n%4) && all(r->length(r)==n,(thermal,fuel,field)) ||
        throw(ArgumentError("missing phase records"))
    duration=last(kinetic)["end_s"]-first(kinetic)["start_s"]
    labels=("preparation","operation","recovery","reset")
    function same(a,b,port)
        isfinite(a) && isfinite(b) && isapprox(a,b;rtol=1e-12,atol=0) ||
            throw(ArgumentError("phase mismatch for $port"))
    end
    phases=Dict{String,Any}[]
    cycles=Dict{String,Any}[]
    incomplete=String[]
    has_service=haskey(evidence["thermal_cycle"],"service_changes_J")
    for i in eachindex(kinetic)
        a,b,c,d=kinetic[i],thermal[i],fuel[i],field[i]
        cycle=1+div(i-1,4)
        name=labels[mod1(i,4)]
        dt=a["end_s"]-a["start_s"]
        dt>0 || throw(ArgumentError("empty phase interval"))
        for row in (a,b,c,d)
            row["cycle"]==cycle && row["phase"]==name || throw(ArgumentError("phase order differs"))
            same(a["start_s"],row["start_s"],"start")
            same(a["end_s"],row["end_s"],"end")
        end
        if i>1
            same(kinetic[i-1]["end_s"],a["start_s"],"phase continuity")
            same(field[i-1]["final_magnetic_J"],d["initial_magnetic_J"],"magnetic continuity")
        end
        loads=b["loads_J"]
        keys(loads)==keys(first(thermal)["loads_J"]) &&
            all(x->isfinite(x) && x>=0,values(loads)) && isfinite(b["gross_J"]) && b["gross_J"]>=0 ||
            throw(ArgumentError("invalid phase electric ports"))
        heat=a["boundary_J"]
        particles=a["particles"]
        same(heat["auxiliary_heating"],loads["auxiliary_wall_plug"]*services.wall_plug_efficiency,"RF power")
        same(heat["quasineutral_fuel"]+heat["edge_neutral_gas"],
            get(loads,"fuel_feed_heating",0.)*services.fuel_feed_heater_efficiency,"fuel heating")
        gas=get(a,"neutral_atoms",Dict())
        edge=particles["edge_neutral_gas"][2]
        bypass=0.
        if !isempty(gas)
            for j=1:2
                same(particles["edge_neutral_gas"][j],gas["ionized"][j],"edge ions")
                # Historical ionization-only phase meters have neither
                # exchange ledger. A one-sided omission is never valid.
                haskey(gas,"cx_net_ions")==haskey(particles,"neutral_cx_transfer") ||
                    throw(ArgumentError("partial charge exchange ledger"))
                swap=0.
                if haskey(gas,"cx_net_ions")
                    swap=gas["cx_net_ions"][j]
                    same(particles["neutral_cx_transfer"][j],swap,"net CX ions")
                    gas["cx_net_ions"][1]==-gas["cx_net_ions"][2] ||
                        throw(ArgumentError("charge exchange changed the total ion number"))
                end
                same(gas["before"][j]+gas["admitted"][j]-swap,
                    gas["after"][j]+gas["ionized"][j]+gas["pump"][j]+gas["escape"][j],"neutral balance")
            end
            edge=gas["admitted"][2]
            bypass=gas["pump"][2]+gas["escape"][2]
        end
        same(particles["quasineutral_fuel"][2]+edge,c["feed_atoms"],"tritium feed")
        same(-particles["nuclear_release_and_transmutation"][2],c["burned_atoms"],"tritium consumption")
        same(-particles["neutral_pump"][2]-particles["cx_neutrals"][2]+bypass,
            c["pumped_atoms"]+c["lost_atoms"],"exhaust partition")
        same(b["net_J"],b["gross_J"]-sum(values(loads)),"plant meters")
        dB=d["final_magnetic_J"]-d["initial_magnetic_J"]
        em=d["signed_energy_J"]["boundary_poynting"]
        # Poynting exchange is not an electrical return. A powered boundary
        # would require its own measured load, including conversion losses.
        iszero(em) || push!(incomplete,"unrouted field boundary work")
        push!(phases,Dict("cycle"=>cycle,"phase"=>name,"start_s"=>a["start_s"],"end_s"=>a["end_s"],
            "gross_J"=>b["gross_J"],"loads_J"=>loads,"net_J"=>b["net_J"],
            "plasma_J"=>a["stored_change_J"],"warm_plant_J"=>b["storage_change_J"],"field_J"=>dB,
            "boundary_poynting_J"=>em,"tritium_reserve_change_kg"=>c["reserve_change_kg"],
            "tritium_feed_atoms"=>c["feed_atoms"],"tritium_pumped_atoms"=>c["pumped_atoms"]))
        haskey(b,"services")==has_service || throw(ArgumentError("incomplete service history"))
        if has_service
            last(phases)["service_changes_J"]=check_service_meters(b,i==1 ? nothing : thermal[i-1]["services"])
            keys(last(phases)["service_changes_J"])==keys(evidence["thermal_cycle"]["service_changes_J"]) ||
                throw(ArgumentError("phase and window service inventories differ"))
        end
        iszero(i%4) || continue
        rows=view(phases,i-3:i)
        total(k)=sum(r[k] for r in rows)
        stores=Dict(k=>total(k) for k in ("plasma_J","warm_plant_J","field_J"))
        if has_service
            merge!(stores,service_interval_changes(view(thermal,i-3:i)).changes)
        end
        debit=sum(x->max(0.,-x),values(stores))
        push!(cycles,Dict("cycle"=>cycle,"gross_J"=>total("gross_J"),"net_J"=>total("net_J"),
            "tritium_reserve_change_kg"=>total("tritium_reserve_change_kg"),
            "store_changes_J"=>stores,"minimum_recharge_J"=>debit,
            "ideal_restored_net_J"=>total("net_J")-debit))
    end
    if has_service
        integrated=service_interval_changes(thermal).changes
        for (k,change) in evidence["thermal_cycle"]["service_changes_J"]
            same(integrated[k],change,k)
        end
    end
    if haskey(evidence,"electric_inventory")
        check_phase_inventory(phases,evidence["electric_inventory"],evidence["start_s"],evidence["end_s"])
    end
    Dict{String,Any}("cycles"=>cycles,"phases"=>phases,"duration_s"=>duration,
        "unmetered"=>unique(incomplete),"status"=>"reconciled",
        "scope"=>"reintegrated independent phase meters; measured stores only, ideal replacement excludes reset losses")
end

# The grid meters integrate the two signs of net power separately. A phase
# may contain both signs, but exports cannot exceed generation, nor imports
# the loads. Test this before netting phases or charging inventory deficits.
function check_grid_exchange(gross,draw,imported,exported)
    all(x->FusionConceptStage01.card_number(x) && x>=0,(gross,draw,imported,exported)) ||
        throw(ArgumentError("invalid phase grid exchange"))
    tol=1e-12max(gross,draw)
    exported-gross<=tol && imported-draw<=tol &&
        abs((exported-imported)-(gross-draw))<=tol ||
        throw(ArgumentError("electric exchange does not reconcile"))
    nothing
end

function check_grid_exchange(row)
    check_grid_exchange(row["gross_J"],sum(values(row["loads_J"])),row["grid_import_J"],row["grid_export_J"])
end

# Check each bus channel before cancellation. A matching total alone
# cannot detect reassignment between pumping, motoring and refrigeration.
function check_phase_inventory(phases,inventory,start_s,end_s)
    same(a,b)=isfinite(a) && isfinite(b) && isapprox(a,b;rtol=1e-12,atol=0)
    !isempty(phases) && same(first(phases)["start_s"],start_s) && same(last(phases)["end_s"],end_s) ||
        throw(ArgumentError("phase electric window differs"))
    loads=inventory["loads_J"]
    for (i,row) in pairs(phases)
        if haskey(row,"grid_import_J") || haskey(row,"grid_export_J")
            check_grid_exchange(row)
        end
        keys(row["loads_J"])==keys(loads) && row["end_s"]>row["start_s"] &&
            (i==1 || same(phases[i-1]["end_s"],row["start_s"])) ||
            throw(ArgumentError("phase electric coverage differs"))
    end
    for (k,v) in loads
        same(sum(row["loads_J"][k] for row in phases),v) ||
            throw(ArgumentError("phase electric channel differs at $k"))
    end
    gross=sum(row["gross_J"] for row in phases)
    used=sum(values(loads))
    same(gross,inventory["gross_J"]) && same(used,inventory["recirculating_J"]) &&
        abs(gross-used-inventory["finite_net_J"])<=1e-12*max(gross,used) ||
        throw(ArgumentError("phase electric total differs"))
    nothing
end

function reactor_cycle_requests(config)
    requests=Any[config[k] for k in ("cycle_evaluation","system_cycle","operating_cycle") if haskey(config,k)]
    if haskey(config,"radial_dynamics")
        push!(requests,FusionConceptStage01.shell_cycle_contract(config["radial_dynamics"],config["run"]))
    end
    requests
end

# Only a repeatable interval has a constant-duty projection. Startup is
# propagated from the installed pools in tritium_periodic_start instead.
function reactor_duty_model(model,steps)
    m=Plant.tritium_forcing_means(steps)
    T=Plant.FuelFloat
    average(f)=sum(T(r.dt_s)*f(r) for r in steps)*T(Plant.TRITIUM_ATOM_KG)/m.period
    core=average(r->T(r.core_feed_s))
    bypass=average(r->hasproperty(r,:neutral_storage_s) ? T(r.neutral_bypass_s) : T(r.feed_s)-T(r.core_feed_s))
    m.reset && min(core,m.burn,m.pump+m.escape)>0 && 0<=bypass<=m.pump+m.escape &&
        abs(core+bypass-m.feed)<=T(1e-10)*m.feed ||
        throw(ArgumentError("unresolved periodic feed, gas bypass or exhaust"))
    half_life_s=hasproperty(model,:half_life_s) ? model.half_life_s : 12.32Plant.FUEL_YEAR_S
    reserve_floor_kg=hasproperty(model,:reserve_floor_kg) ? model.reserve_floor_kg : 0.
    permeation_s_inv=hasproperty(model,:permeation_s_inv) ? model.permeation_s_inv : ntuple(_->0.,5)
    loss=log(T(2))/T(half_life_s)+T(first(permeation_s_inv))
    fraction=(1+loss*T(first(model.residence_s)))*m.burn/core
    Plant.TritiumFuelCycle(;burn_atoms_s=Float64(m.burn/Plant.TRITIUM_ATOM_KG),
        TBR=Float64(m.bred/m.burn),burn_fraction=Float64(fraction),
        model.residence_s,permeation_s_inv,half_life_s,reserve_floor_kg,
        edge_feed_atoms_s=Float64(bypass/Plant.TRITIUM_ATOM_KG),
        exhaust_recovery_fraction=Float64(m.pump/(m.pump+m.escape)))
end

function reactor_period_supply(model,steps)
    projected=reactor_duty_model(model,steps)
    stationary=Plant.tritium_stationary_inventory(projected)
    mean=Plant.tritium_periodic_mean(model,steps)
    parameters=(;projected.burn_atoms_s,projected.TBR,projected.burn_fraction,
        projected.edge_feed_atoms_s,projected.exhaust_recovery_fraction)
    (;parameters,stationary,mean,sustainable=stationary.sustainable &&
        mean.supply_interval.actual_feed_in_interval && mean.nonnegative_with_reserve_floor)
end

function reactor_period_supplies(model,rates,lower,grid,task)
    ref=FusionConceptStage01.Accounting.first_observed_cycle(task)
    length(lower)==length(rates) || throw(DimensionMismatch("sampling and nominal clocks"))
    map(ref:length(grid.indexes)) do cycle
        ix=grid.indexes[cycle]
        span=first(ix):last(ix)-1
        nominal=reactor_period_supply(model,view(rates,span))
        sampling=reactor_period_supply(model,view(lower,span))
        (;cycle,nominal,sampling)
    end
end

function reactor_cycle_observations!(evidence,w,config,fuel_trace=nothing,thermal_trace=nothing,hybrid=nothing)
    gaps=evidence["cycle_gaps"]
    requests=reactor_cycle_requests(config)
    haskey(config,"radial_dynamics") && push!(gaps,"moving shell volume, liner and circuit co-energy history")
    isempty(requests) && (push!(gaps,"no declared operating cycle");return)
    all(==(first(requests)),requests) || (push!(gaps,"conflicting cycle declarations");return)
    try
        audit=reactor_kinetic_cycle_audit(w,first(requests))
        evidence["kinetic_cycle"]=audit
        spectra=get(w,:spectral_history,nothing)
        if spectra===nothing || get(spectra,"cycles",nothing)!=audit["cycles"] ||
                get(spectra,"observed_steps",nothing)!=length(w.step_observations) ||
                get(spectra,"phase_edges_s",nothing)!=first(requests)["phase_edges_s"] ||
                get(spectra,"observed_boundaries",nothing)!=4*audit["cycles"]
            push!(gaps,"incomplete same-phase energy spectra")
        elseif !(0<=get(spectra,"maximum_same_phase_drift",Inf)<=audit["reset_tolerance"])
            push!(gaps,"energy spectra did not recover at phase boundaries")
        end
        audit["status"]=="computed" || push!(gaps,"kinetic phase states, inventories, rates or ports did not repeat")
    catch err
        err isa Union{ArgumentError,KeyError,DimensionMismatch} || rethrow()
        push!(gaps,sprint(showerror,err))
    end
    inventory=get(get(config,"l5_verification",Dict()),"fuel_cycle",Dict())
    periodic=reactor_periodic_mode(config)
    rates=grid=installed=nothing
    if periodic && fuel_trace!==nothing
        task=only(requests)
        installed=(;initial_kg=inventory["initial_inventory_kg"],initial_pumped_kg=inventory["initial_pumped_kg"])
        try
            rates=reactor_tritium_steps(w,fuel_trace.breeding)
            clock=[w.time_start_s;[r.time_end_s for r in w.step_observations]]
            grid=FusionConceptStage01.Accounting.cycle_sample_grid(task,clock)
            seed=Plant.tritium_periodic_start(fuel_trace.model,rates,grid.indexes;
                installed...,preheat_cycles=task["preheat_cycles"],rtol=get(task,"reset_tolerance",1e-3))
            evidence["periodic_fuel_start"]=Receipts.portable_mhd(seed)
        catch err
            err isa Union{ArgumentError,DomainError,KeyError,DimensionMismatch} || rethrow()
            push!(gaps,"periodic fuel startup: "*sprint(showerror,err))
        end
    end
    if fuel_trace===nothing || !all(k->haskey(inventory,k),("initial_inventory_kg","initial_pumped_kg"))
        push!(gaps,"missing six-pool initial inventory, pump partition or resolved fuel response")
    else
        try
            result=reactor_tritium_cycle_audit(w,first(requests),fuel_trace.model,fuel_trace.breeding;
                initial_kg=inventory["initial_inventory_kg"],initial_pumped_kg=inventory["initial_pumped_kg"])
            evidence["tritium_cycle"]=result
            result["status"]=="computed" || push!(gaps,"sampled six-pool inventories, rates or supply did not recover")
            result["continuous_supply_established"] || push!(gaps,"continuous reserve floor unresolved")
            sensitivity=result["breeding_sensitivity"]
            if get(get(result,"sampling_handoff",Dict()),"excluded",false)
                push!(gaps,"no common installed blanket can reach nominal and sampling periodic states")
            end
            if periodic && grid!==nothing && haskey(sensitivity,"lower_bred_atoms_s")
                lower=[merge(r,(;bred_s=sensitivity["lower_bred_atoms_s"][i])) for (i,r) in pairs(rates)]
                supply=reactor_period_supplies(fuel_trace.model,rates,lower,grid,task)
                evidence["tritium_periods"]=Receipts.portable_mhd(supply)
                all(s->s.nominal.sustainable && s.sampling.sustainable,supply) ||
                    push!(gaps,"period feed or stationary supply fails at nominal or sampling lower")
                evidence["sampling_lower_periodic_start"]=Receipts.portable_mhd(
                    Plant.tritium_periodic_start(fuel_trace.model,lower,grid.indexes;
                        installed...,preheat_cycles=task["preheat_cycles"],rtol=get(task,"reset_tolerance",1e-3)))
            end
            get(sensitivity,"continuous_supply_established",false) &&
                sensitivity["maximum_atomic_relative_defect"]<1e-12 ||
                push!(gaps,"reserve not established under phase-resolved breeding sampling uncertainty")
        catch err
            err isa Union{ArgumentError,DomainError,KeyError,DimensionMismatch} || rethrow()
            push!(gaps,"tritium cycle: "*sprint(showerror,err))
        end
    end
    if thermal_trace===nothing
        push!(gaps,"no transient wall and coolant enthalpy trajectory on the kinetic phases")
    else
        try
            heat=reactor_thermal_cycle_audit(w,first(requests),thermal_trace)
            evidence["thermal_cycle"]=heat
            heat["status"]=="computed" || push!(gaps,"thermal inventories, rates or ports did not recover")
            heat["all_electric_steps"] || push!(gaps,"missing phase-resolved electrical conversion")
        catch err
            err isa Union{ArgumentError,KeyError,DomainError,DimensionMismatch} || rethrow()
            if err isa DomainError && err.msg=="periodic wall outside limits"
                evidence["periodic_wall_range_K"]=collect(err.val)
            end
            push!(gaps,"thermal cycle: "*sprint(showerror,err))
        end
    end
    field=hybrid===nothing ? nothing : get(hybrid,:field_history,nothing)
    cycle=field===nothing ? nothing : get(field,:cycle,nothing)
    if cycle===nothing
        push!(gaps,"missing magnetic and plasma phase observations")
    else
        evidence["hybrid_cycle"]=cycle
        get(cycle,"status",nothing)=="computed" ||
            push!(gaps,get(cycle,"reason","magnetic fields, fluid cells, alpha inventories, rates or ports did not recover"))
        if haskey(cycle,"phases") && haskey(evidence,"kinetic_cycle")
            a=cycle["phases"];b=evidence["kinetic_cycle"]["phases"]
            length(a)==length(b) && all(x["phase"]==y["phase"] && x["cycle"]==y["cycle"] &&
                isapprox(x["start_s"],y["start_s"];rtol=1e-12) &&
                isapprox(x["end_s"],y["end_s"];rtol=1e-12) for (x,y) in zip(a,b)) ||
                push!(gaps,"magnetic and kinetic phase boundaries differ")
        end
    end
    if thermal_trace!==nothing && all(k->haskey(get(evidence,k,Dict()),"phases"),
            ("kinetic_cycle","thermal_cycle","tritium_cycle","hybrid_cycle")) && evidence["thermal_cycle"]["all_electric_steps"]
        try
            meters=reactor_phase_meters(evidence,thermal_trace.services)
            evidence["phase_meters"]=meters
            append!(gaps,meters["unmetered"])
        catch err
            err isa Union{ArgumentError,DomainError,KeyError,DimensionMismatch} || rethrow()
            push!(gaps,"independent phase meters: "*sprint(showerror,err))
        end
    end
    history=get(evidence,"thermal_cycle",Dict())
    if haskey(history,"service_changes_J")
        history["service_storage_defect"]<=history["reset_tolerance"] ||
            push!(gaps,"return, shaft or cold store did not reset")
        if all(q->get(get(q["services"],"service_model",Dict()),"model_contract_numerical_verified",false) &&
                any(k->startswith(k,"secondary/"),keys(q["services"]["storage_J"])),history["phases"])
            evidence["service_models"]=[q["services"]["service_model"] for q in history["phases"]]
        else
            push!(gaps,"secondary fluid residence, off-design conversion and cold material response unresolved")
        end
        all(q->haskey(q["services"],"shaft_meters_J"),history["phases"]) ||
            push!(gaps,"shaft recharge and motor losses unresolved")
    else
        push!(gaps,"secondary cycle and cryogenic transients and external recharge require independent phase histories")
    end
    if fuel_trace!==nothing && hasproperty(fuel_trace.breeding,:geometry_sha256)
        scope=breeding_response_scope(fuel_trace.breeding)
        evidence["breeding_response_scope"]=scope
        evidence["spectrum_geometry_id"]=FusionConceptStage01.discovery_contract_digest(scope)
    end
    contract=get(get(config,"l5_verification",Dict()),"breeding_uncertainty",nothing)
    if contract===nothing || !haskey(evidence,"tritium_cycle")
        push!(gaps,"sampling sensitivity does not bound breeding model error")
    else
        try
            joint=joint_breeding_audit(w,first(requests),fuel_trace.model,fuel_trace.breeding,
                evidence["tritium_cycle"]["breeding_sensitivity"],contract,inventory)
            evidence["joint_breeding"]=joint
            if periodic && grid!==nothing
                # Re-shoot the simultaneous sampling + model lower trajectory.
                # A nominally large buffer cannot serve as its periodic solution.
                task=only(requests)
                compare=Plant.tritium_common_handoff(fuel_trace.model,rates,joint["lower_bred_atoms_s"],
                    grid.indexes,task["preheat_cycles"])
                evidence["joint_handoff"]=Receipts.portable_mhd(compare)
                compare.excluded && push!(gaps,"no common installed blanket can reach nominal and joint periodic states")
                shifted=[merge(r,(;bred_s=joint["lower_bred_atoms_s"][i])) for (i,r) in pairs(rates)]
                evidence["joint_lower_periodic_start"]=Receipts.portable_mhd(
                    Plant.tritium_periodic_start(fuel_trace.model,shifted,grid.indexes;
                        installed...,preheat_cycles=task["preheat_cycles"],rtol=get(task,"reset_tolerance",1e-3)))
            end
            joint["continuous_supply_established"] || push!(gaps,"joint breeding lower bound fails supply")
        catch err
            err isa Union{ArgumentError,DomainError,KeyError,DimensionMismatch} || rethrow()
            push!(gaps,"breeding uncertainty: "*sprint(showerror,err))
        end
    end
end

"""Evaluate an independent L5 window with the actual computed subsystems.

Only the fixed-geometry, stationary boundary value problem can use a
stationary thermal field and the six-pool fixed point. A periodic task
requires transient inventories at each phase, even when its end powers
agree. Short magnetic probes are reported on their own clock.
"""
# Compare the actual piecewise-constant port drives used by the pool
# propagator. No interpolation of a particle stock or sampled end state.
function reactor_fuel_observation(w,rates,subject,geometry,cut;declared_duration=nothing)
    rows=w.step_observations
    length(rows)==length(rates)>0 || throw(ArgumentError("incomplete fuel drive"))
    same(x,y)=isapprox(x,y;rtol=1e-12,atol=0)
    first_time=w.time_start_s
    last_time=w.time_end_s
    neutral=hasproperty(first(rates),:neutral_storage_s)
    fields=[:feed_s,:pumped_s,:escape_s,:burn_s,:bred_s]
    neutral && push!(fields,:neutral_storage_s)
    clock=Float64[first_time]
    values=Vector{Float64}[]
    for (row,r) in zip(rows,rates)
        same(row.time_start_s,last(clock)) && row.time_end_s>last(clock) &&
            same(row.time_end_s-row.time_start_s,r.dt_s) && hasproperty(r,:neutral_storage_s)==neutral &&
            all(k->hasproperty(r,k),fields) || throw(ArgumentError("invalid fuel port grid"))
        v=Float64[getproperty(r,k) for k in fields]
        all(isfinite,v) && all(>=(0),view(v,1:5)) || throw(ArgumentError("invalid fuel port rate"))
        push!(clock,row.time_end_s)
        push!(values,v)
    end
    same(last(clock),last_time) && cut<last_time && any(x->same(x,cut),clock) ||
        throw(ArgumentError("preheat must be a common fuel boundary"))
    observation=(;subject,geometry,clock,cut,order=String.(fields),values,durations_s=[r.dt_s for r in rates])
    if any(r->hasproperty(r,:port_atoms),rates)
        all(r->hasproperty(r,:port_atoms),rates) || throw(ArgumentError("partial component history"))
        observation=merge(observation,(;port_atoms=[r.port_atoms for r in rates]))
    end
    declared_duration===nothing && return observation
    # For uniform installed grids retain the output timestamps, plus
    # the actual declared duration and step count used to generate them.
    n=length(rows)
    dt=declared_duration/n
    if iszero(first_time) && all(i->clock[i+1]==i*dt,1:n)
        return merge(observation,(;declared_duration))
    end
    observation
end

function reactor_fuel_grid(x)
    T=Rational{BigInt}
    p=get(x,:declared_duration,nothing)
    p===nothing && return T.(x.clock)
    n=length(x.values)
    iszero(first(x.clock)) && all(i->x.clock[i+1]==i*(p/n),1:n) ||
        throw(ArgumentError("fuel clock was not produced by the declared uniform grid"))
    [T(p)*i/n for i in 0:n]
end

function reactor_fuel_components(observation)
    T=Rational{BigInt}
    raw=get(observation,:port_atoms,nothing)
    raw===nothing && return [T.(v) for v in observation.values]
    length(raw)==length(observation.values)==length(observation.durations_s) ||
        throw(ArgumentError("incomplete component count grid"))
    map(raw,observation.values,observation.durations_s) do parts,v,dt
        map(observation.order,v) do name,rate
            k=Symbol(name)
            k==:bred_s && return T(rate)
            counts=Plant.tritium_port_parts(parts,k)
            all(x->FusionConceptStage01.card_number(x) && x>=0,counts) &&
                Plant.tritium_count_rate(counts,k,dt)==rate ||
                throw(ArgumentError("fuel component and reference rate differ"))
            Plant.tritium_integrated_parts(counts,k,T)/T(dt)
        end
    end
end

function reactor_fuel_discrepancy(a,b)
    same(x,y)=isapprox(x,y;rtol=1e-12,atol=0)
    a.subject==b.subject && a.geometry==b.geometry && a.order==b.order &&
        a.cut==b.cut && first(a.clock)==first(b.clock) ||
        throw(ArgumentError("mismatched fuel installation, ports or observation window"))
    for z in (a,b)
        length(z.clock)==length(z.values)+1 && all(>(0),diff(z.clock)) &&
            any(x->same(x,z.cut),z.clock) && all(v->length(v)==length(a.order) && all(isfinite,v),z.values) ||
            throw(ArgumentError("incomplete fuel refinement"))
    end
    hasproperty(a,:port_atoms)==hasproperty(b,:port_atoms) ||
        throw(ArgumentError("unpaired fuel components"))
    va,vb=reactor_fuel_components(a),reactor_fuel_components(b)
    ca,cb=reactor_fuel_grid(a),reactor_fuel_grid(b)
    last(ca)==last(cb) || throw(ArgumentError("different fuel durations"))
    i=j=1
    t=first(ca)
    T=Rational{BigInt}
    up(x)=Plant.electric_endpoint(x,RoundUp)
    prefix=zeros(T,length(a.order))
    observed=zero(prefix)
    peak=zero(prefix)
    while i<=length(a.values) && j<=length(b.values)
        x,y=ca[i+1],cb[j+1]
        stop=min(x,y)
        stop>t || throw(ArgumentError("invalid fuel intersection"))
        delta=abs.(va[i].-vb[j])
        peak=max.(peak,delta)
        split=clamp(T(a.cut),T(t),T(stop))
        prefix .+= (split-T(t)).*delta
        observed .+= (T(stop)-split).*delta
        t=stop
        x<=y && (i+=1)
        y<=x && (j+=1)
    end
    t==last(ca) || throw(ArgumentError("uncovered fuel reference"))
    # Charge each rounding sliver through the absolute change of its
    # neighbouring rates, including the last sample against zero.
    clock_atoms=zero(prefix)
    minspan=last(ca)-first(ca)
    for (z,grid,rates) in ((a,ca,va),(b,cb,vb))
        length(z.durations_s)==length(z.values) &&
            all(x->FusionConceptStage01.card_number(x) && x>0,z.durations_s) &&
            all(same.(z.durations_s,diff(z.clock))) || throw(ArgumentError("unbound fuel integration durations"))
        propagated=first(grid)
        for k in 2:length(grid)
            propagated+=T(z.durations_s[k-1])
            # The pool integrator advances by dt_s. Its exact cumulative
            # clock can differ even when i*dt_s rounds to the declared end.
            left,right=extrema((T(z.clock[k]),grid[k],propagated))
            left==right && continue
            split=clamp(T(z.cut),left,right)
            prior=rates[k-1]
            after=k==length(grid) ? zero(prior) : rates[k]
            delta=abs.(prior.-after)
            clock_atoms.+=(right-left).*delta
            prefix.+=(split-left).*delta
            observed.+=(right-split).*delta
        end
        minspan=min(minspan,propagated-first(grid))
    end
    weights=length(peak)==6 ? [2,2,2,1,1,2] : [2,2,2,1,1]
    # This allowance is a numerical inventory charge. It does not
    # pretend that a small integral bounds instantaneous pulse height.
    span=min(minspan,min(T(last(a.clock)),T(last(b.clock)))-first(ca))
    (;order=a.order,maximum_absolute_atoms_s=up.(peak),clock_absolute_atoms=up.(clock_atoms),
        startup_absolute_atoms=up.(prefix),clock_allowance_atoms_s=up.(clock_atoms./span),
        observed_absolute_atoms=up.(observed),inventory_allowance_kg=up(dot(weights,prefix.+observed)*T(Plant.TRITIUM_ATOM_KG)),
        scope="paired numerical discrepancy on measured piecewise-constant drives; physical uncertainty separate")
end

function reactor_fuel_envelope(c,delta)
    delta===nothing && return c
    # These are separate physical and numerical contributions. They may
    # have the same sign. A missing physical term stays missing.
    peak=delta.maximum_absolute_atoms_s
    physical=c["port_absolute_errors_atoms_s"]
    length(physical)==5 && all(x->x isa Real && !(x isa Bool) && isfinite(x) && x>=0,physical) ||
        throw(ArgumentError("invalid absolute fuel errors"))
    out=Dict{String,Any}(c)
    length(peak) in (5,6) && all(x->FusionConceptStage01.card_number(x) && x>=0,peak) ||
        throw(ArgumentError("invalid port discrepancy"))
    T=Rational{BigInt}
    combined(x,y)=Plant.electric_endpoint(T(x)+T(y),RoundUp)
    clock=get(delta,:clock_allowance_atoms_s,zero(peak))
    length(clock)==length(peak) && all(x->FusionConceptStage01.card_number(x) && x>=0,clock) ||
        throw(ArgumentError("invalid clock discrepancy"))
    peak=combined.(peak,clock)
    out["port_absolute_errors_atoms_s"]=combined.(physical,peak[1:5])
    k="neutral_storage_absolute_error_atoms_s"
    if length(peak)==6 && haskey(c,k)
        e=c[k]
        e isa Real && !(e isa Bool) && isfinite(e) && e>=0 || throw(ArgumentError("invalid neutral error"))
        out[k]=combined(e,peak[6])
    end
    out
end

# Replay the installed processing line from the measured kinetic ports.
# The constant-duty parameters do not replace the stepwise forcing.
function replay_direct_inventory(data,operation,fuel,bins,observed)
    installed=data["fuel_cycle"]
    window=data["steady_overlap"]
    direct=operation["direct_inventory"]
    inputs=installed["initial_inventory_kg"]
    pump0=installed["initial_pumped_kg"]
    same(x,y)=FusionConceptStage01.card_number(x) && FusionConceptStage01.card_number(y) &&
        isapprox(x,y;rtol=1e-12,atol=0.)
    direct["initial_kg"]==window["initial_kg"]==inputs &&
        direct["initial_pumped_kg"]==window["initial_pumped_kg"]==pump0 || return false
    steps=fuel["step_observations"]
    n=length(steps)
    n==length(direct["rates"])==length(direct["steps"])>0 && length(direct["times_s"])==n+1 || return false
    dt=observed/n
    rates=map(eachindex(steps)) do i
        row=steps[i]
        port(k)=row["particle_ports"][k][2]
        neutral=get(last(row["shell_observations"]),"neutral",nothing)
        gas=neutral===nothing ? nothing : neutral[2]
        core=port("quasineutral_fuel")
        edge=port("edge_neutral_gas")
        cx=-port("cx_neutrals")
        solpump=row["pumped_tritium_atoms"]
        solout=row["escaped_tritium_atoms"]
        wall=gas===nothing ? 0. : gas["pump"]
        loss=gas===nothing ? 0. : gas["escape"]
        swap=gas===nothing ? 0. : get(gas,"cx_gain",0.)-get(gas,"cx_donor",0.)
        feed=gas===nothing ? edge : gas["admitted"]
        burn=-port("nuclear_release_and_transmutation")
        births=sum((g["neutron_count"]*g["blanket_lithium_per_birth"] for g in bins if g["step"]==i);init=0.)
        same(burn,sum(s["neutron_count"] for s in row["shell_observations"])) &&
            same(-port("neutral_pump"),solpump+solout) &&
            same(row["time_start_s"],direct["times_s"][i]) && same(row["time_end_s"],direct["times_s"][i+1]) ||
            throw(ArgumentError("inconsistent source or pump history"))
        extra=gas===nothing ? (;) : (;neutral_before=sum(gas["before"][1:3]),neutral_after=sum(gas["after"][1:3]),
            neutral_storage_s=(feed-gas["ionized"]-swap-wall-loss)/dt,neutral_bypass_s=(wall+loss)/dt)
        if gas!==nothing && (haskey(gas,"cx_gain") || haskey(direct["rates"][i],"cx_net_ions_s"))
            extra=merge(extra,(;cx_net_ions_s=swap/dt))
        end
        counts=(;feed_s=[core,feed],pumped_s=[solpump,wall],escape_s=[solout,loss,cx],burn_s=[burn])
        if gas!==nothing
            counts=merge(counts,(;neutral_before=gas["before"][1:3],neutral_after=gas["after"][1:3],
                neutral_storage_s=[feed,gas["ionized"],get(gas,"cx_gain",0.),get(gas,"cx_donor",0.),wall,loss]))
        elseif haskey(fuel,"atomic_gas")
            extra=(;pulsed_inlet=true)
        end
        (;dt_s=dt,port_atoms=counts,feed_s=(core+feed)/dt,pumped_s=(solpump+wall)/dt,escape_s=(solout+loss+cx)/dt,
            cx_s=cx/dt,sol_pump_s=solpump/dt,sol_escape_s=solout/dt,wall_pump_s=wall/dt,wall_escape_s=loss/dt,
            burn_s=burn/dt,bred_s=births/dt,core_feed_s=(haskey(fuel,"atomic_gas") ? core+edge+swap : core)/dt,extra...)
    end
    function matches(a,b)
        if b isa Bool
            return a===b
        elseif b isa NamedTuple
            return a isa AbstractDict && length(a)==length(b) && all(matches(get(a,string(k),nothing),v) for (k,v) in pairs(b))
        elseif b isa AbstractVector
            return a isa AbstractVector && length(a)==length(b) && all(matches(x,y) for (x,y) in zip(a,b))
        end
        same(a,b)
    end
    # Earlier archives have only rates in the direct table. Reconstruct
    # original components in both cases, never infer them from a sum.
    # The D and T endpoint records were added to the same paired ledger.
    paired=get(get(operation,"deuterium_supply",Dict()),"steps",[])
    detailed=any(s->haskey(s,"endpoints"),paired) ||
        any(s->haskey(s,"port_atoms") || haskey(s,"pulsed_inlet"),direct["rates"])
    encoded=if detailed
        rates
    else
        [Base.structdiff(r,NamedTuple{(:port_atoms,:pulsed_inlet)}) for r in rates]
    end
    matches(direct["rates"],encoded) || return false
    parameters=(;residence_s=Tuple(installed["residence_s"]),permeation_s_inv=Tuple(installed["permeation_s_inv"]),
        (Symbol(k)=>installed[k] for k in ("half_life_s","reserve_floor_kg") if haskey(installed,k))...)
    meanrate(k)=sum(getproperty(r,k)*dt for r in rates)/observed
    source=(;burn_atoms_s=meanrate(:burn_s),pumped_tritium_atoms_s=meanrate(:pumped_s),
        escaped_cold_tritium_atoms_s=meanrate(:escape_s)-meanrate(:cx_s),charge_exchange_tritium_atoms_s=meanrate(:cx_s),
        core_feed_atoms_s=meanrate(:core_feed_s),edge_feed_atoms_s=hasproperty(first(rates),:neutral_bypass_s) ?
            meanrate(:neutral_bypass_s) : meanrate(:feed_s)-meanrate(:core_feed_s))
    projected=reactor_fuel_cycle_parameters(source,parameters)
    model=if projected===nothing
        idx=findfirst(s->same(s["time_start_s"],window["preheat_end_s"]),steps)
        idx===nothing && return false
        reactor_duty_model(parameters,view(rates,idx:n))
    else
        Plant.TritiumFuelCycle(;source.burn_atoms_s,TBR=operation["tritium_partition"]["blanket_lithium_TBR"],projected...)
    end
    tr=Plant.tritium_driven_trajectory(model,rates;initial_kg=inputs,initial_pumped_kg=pump0)
    matches(direct["steps"],tr.states) && same(direct["mean_TBR"],model.TBR) &&
        same(direct["continuous_reserve_lower_kg"],tr.continuous_reserve_lower_kg) &&
        direct["continuous_supply_established"]===tr.continuous_supply_established
end

function reactor_direct_inventory(w,fuel_trace,c,inventory;with_trace=false)
    rates=reactor_tritium_steps(w,fuel_trace.breeding)
    initial_kg=c["initial_kg"]
    initial_pumped_kg=c["initial_pumped_kg"]
    initial_kg==inventory["initial_inventory_kg"] && initial_pumped_kg==inventory["initial_pumped_kg"] ||
        throw(ArgumentError("steady fuel initial state differs from installed inventory"))
    isapprox(c["duration_s"],w.duration_s;rtol=1e-12) || throw(ArgumentError("steady fuel clock mismatch"))
    warm=get(c,"preheat_end_s",nothing)
    receipt=nothing
    function overlap(i,before,operator,after)
        time=w.step_observations[i].time_start_s
        isapprox(time,warm;rtol=1e-12,atol=0) || return
        state,receipt=restore_preheat("fuel",time,rates[i].dt_s,before)
        restored=operator*state
        preheat_overlap!(receipt,after,restored)
        receipt["read_existing"] ? restored : after
    end
    tr=Plant.tritium_driven_trajectory(fuel_trace.model,rates;initial_kg,initial_pumped_kg,
        resume=warm===nothing ? nothing : overlap)
    fixed=Plant.tritium_stationary_inventory(fuel_trace.model)
    error(a,b)=abs(a-b)/max(abs(a),abs(b),floatmin(Float64))
    sampled=[initial_kg, [x.inventory_kg for x in tr.states]...]
    measured=[w.initial_moments,[r.inventory for r in w.step_observations]...]
    disagreement=maximum(error(a[1],m["density_m3"][2]*m["volume_m3"]*Plant.TRITIUM_ATOM_KG)
        for (a,m) in zip(sampled,measured))
    result=Dict{String,Any}("initial_kg"=>initial_kg,"initial_pumped_kg"=>initial_pumped_kg,
        "times_s"=>[w.time_start_s;[r.time_end_s for r in w.step_observations]],
        "steps"=>Receipts.portable_mhd(tr.states),"rates"=>Receipts.portable_mhd(rates),
        "minimum_TBR"=>fixed.minimum_TBR,"fixed_point_sustainable"=>fixed.sustainable,
        "exhaust_recovery_fraction"=>fuel_trace.model.exhaust_recovery_fraction,
        "mean_TBR"=>fuel_trace.model.TBR,"steady_inventory_kg"=>fixed.inventory_kg,
        "maximum_pool_error"=>[maximum(error(a[j],fixed.inventory_kg[j]) for a in sampled) for j=1:6],
        "maximum_atomic_relative_defect"=>tr.maximum_atomic_relative_defect,
        "continuous_reserve_lower_kg"=>tr.continuous_reserve_lower_kg,
        "continuous_supply_established"=>tr.continuous_supply_established,
        "maximum_plasma_defect"=>disagreement,"exhaust"=>reactor_isotope_exhaust(w.step_observations))
    start=warm===nothing ? 1 : findfirst(r->isapprox(r.time_start_s,warm;rtol=1e-12),w.step_observations)
    start===nothing && throw(ArgumentError("fuel preheat boundary missing"))
    observed=view(rates,start:length(rates))
    # Convert each original density and volume before multiplication.
    # Subtracting rounded totals first can erase the entire burn.
    mass(m)=Plant.FuelFloat(m["volume_m3"])*Plant.FuelFloat(m["density_m3"][2])*Plant.FuelFloat(Plant.TRITIUM_ATOM_KG)
    plasma_step_errors_kg=[Float64(abs(mass(measured[i+1])-mass(measured[i])-tr.states[i].plasma_change_kg))
        for i in eachindex(tr.states)]
    result["plasma_step_errors_kg"]=plasma_step_errors_kg
    result["absolute_plasma_discrepancy_kg"]=sum(plasma_step_errors_kg)
    result["observation_initial_kg"]=sampled[start]
    result["observation_initial_pumped_kg"]=start==1 ? initial_pumped_kg : tr.states[start-1].pumped_kg
    result["projection_scope"]=get(fuel_trace,:projection_scope,"full_window")
    result["observation_start_s"]=w.step_observations[start].time_start_s
    observed_model=try
        warm===nothing ? fuel_trace.model : reactor_duty_model(fuel_trace.model,observed)
    catch err
        err isa ArgumentError || rethrow()
        result["observation_projection_gap"]=sprint(showerror,err)
        nothing
    end
    if observed_model!==nothing
        target=Plant.tritium_stationary_inventory(observed_model)
        result["observation_steady_inventory_kg"]=target.inventory_kg
        result["observation_TBR"]=observed_model.TBR
        result["observation_maximum_pool_error"]=[maximum(error(a[j],target.inventory_kg[j])
            for a in view(sampled,start:length(sampled))) for j=1:6]
    end
    result["observation_supply_interval"]=Receipts.portable_mhd(Plant.tritium_supply_interval(fuel_trace.model,observed))
    receipt===nothing || (result["preheat"]=receipt)
    with_trace ? (;result,rates,states=tr.states,tr,observed_model) : result
end

# Apply the post-startup stationary projection to the actual observed
# ports, retaining the complete installed history for the sampling shift.
function reactor_observed_duty(w,fuel_trace,c,direct)
    start=preheat_integer_steps(c["preheat_end_s"],w.integration_step_s)+1
    model=fuel_trace.model
    rates=direct.rates
    sampling_startup=tritium_sampling_sensitivity(w,rates,model,fuel_trace.breeding;
        initial_kg=c["initial_kg"],initial_pumped_kg=c["initial_pumped_kg"])
    haskey(sampling_startup,"lower_bred_atoms_s") || throw(ArgumentError("missing observed breeding sampling envelope"))
    lower=[merge(r,(;bred_s=sampling_startup["lower_bred_atoms_s"][i])) for (i,r) in pairs(rates)]
    rows=w.step_observations
    length(rows)==length(rates) && 1<start<length(rows) &&
        isapprox(rows[start].time_start_s,c["preheat_end_s"];rtol=1e-12,atol=0) ||
        throw(ArgumentError("missing steady sample clock"))
    ix=start:length(rows)
    part=view(rates,ix)
    observed=hasproperty(direct,:observed_model) ? direct.observed_model : reactor_duty_model(model,part)
    observed===nothing && throw(ArgumentError("unavailable observed fuel projection"))
    nominal=reactor_period_supply(model,part)
    sampling=reactor_period_supply(model,view(lower,ix))
    atoms(i)=rows[i].inventory["density_m3"][2]*rows[i].inventory["volume_m3"]
    measured=sum(rates[i].dt_s*(atoms(i-1)+atoms(i))/2 for i in ix)/sum(r.dt_s for r in part)
    reference=nominal.stationary.inventory_kg[1]/Plant.TRITIUM_ATOM_KG
    difference=abs(measured-reference)/max(measured,reference,floatmin(Float64))
    supply=(;nominal,sampling,measured_mean_atoms=measured,constant_duty_atoms=reference,
        relative_difference=difference,start_s=rows[start].time_start_s,end_s=w.time_end_s,sampling_startup)
    (;observed,supply)
end

function observed_duty_sustainable(s)
    s["nominal"]["sustainable"] && s["sampling"]["sustainable"] &&
        s["sampling_startup"]["continuous_supply_established"] &&
        s["sampling_startup"]["maximum_atomic_relative_defect"]<1e-12
end

function observed_service_drift(phase)
    haskey(phase,"service_steps") || throw(ArgumentError("missing steady service observations"))
    steps=service_phase_steps(phase)
    samples=map(steps) do s
        m=s["services"]
        (;before=m["initial_state"],after=m["final_state"],storage=m["storage_J"],
            incoming=m["inputs_J"],outgoing=m["outputs_J"])
    end
    thermal_service_drift(samples,false)
end

function reactor_steady_overlap(w,fuel_trace,thermal,field,c,direct)
    missing=String[k for k in ("port_absolute_errors_atoms_s","inventory_error_bound_kg",
        "thermal_relative_uncertainty","relative_error_bound") if !haskey(c,k)]
    if any(r->hasproperty(r,:neutral_storage_s),direct.rates) && !haskey(c,"neutral_storage_absolute_error_atoms_s")
        push!(missing,"neutral_storage_absolute_error_atoms_s")
    end
    get(thermal,"all_electric_steps",false)===true || push!(missing,"complete conversion history")
    haskey(thermal,"service_storage_defect") && !isempty(get(thermal,"phases",[])) &&
        all(p->haskey(get(p,"services",Dict()),"service_model"),thermal["phases"]) ||
        push!(missing,"steady service inventories")
    isempty(missing) || throw(ArgumentError("missing overlap evidence: "*join(missing,", ")))
    effective=reactor_fuel_envelope(c,get(fuel_trace,:port_discrepancy,nothing))
    fuel=Plant.measured_tritium_overlap(fuel_trace.model,direct.rates,effective,direct.tr;
        plasma_step_errors_kg=direct.result["plasma_step_errors_kg"])
    phase=last(thermal["phases"])
    isapprox(phase["start_s"],fuel.preheat_s;rtol=1e-12,atol=0) &&
        isapprox(phase["end_s"],w.time_end_s;rtol=1e-12,atol=0) &&
        isapprox(phase["end_s"]-phase["start_s"],fuel.duration_s;rtol=1e-12,atol=0) ||
        throw(ArgumentError("heat and fuel observation clocks differ"))
    outlet=phase["outlet_enthalpy_J"]/fuel.duration_s
    target=iszero(fuel.preheat_s) ? field.outlet_enthalpy_rise_W : thermal["observation_outlet_reference_W"]
    power_error=abs(outlet-target)/max(abs(outlet),abs(target),floatmin(Float64))
    drift=thermal["overlap_temperature_error"]
    storage=thermal["overlap_storage_fraction"]
    input_bound=c["thermal_relative_uncertainty"]
    0<=input_bound<1 || throw(ArgumentError("invalid thermal uncertainty"))
    service_drift=observed_service_drift(phase)
    isapprox(service_drift,thermal["service_storage_defect"];rtol=1e-12,atol=0) ||
        throw(ArgumentError("steady service drift differs from step history"))
    error=max(drift,storage,power_error,service_drift)+
        thermal["maximum_step_balance_defect"]+thermal["mapped_heat_defect"]+input_bound
    ok=fuel.verified && error<=c["relative_error_bound"]
    Dict("model_contract_numerical_verified"=>ok,"experimental_calibration_status"=>"unverified",
        "fuel"=>Receipts.portable_mhd(fuel),"thermal_error_bound"=>error,
        "effective_port_errors_atoms_s"=>effective["port_absolute_errors_atoms_s"],
        "effective_neutral_error_atoms_s"=>get(effective,"neutral_storage_absolute_error_atoms_s","absent"),
        "outlet_flux_error"=>power_error,"thermal_drift"=>drift,"absolute_storage_fraction"=>storage)
end

function reactor_operation_evidence(w,plant,hybrid,config,feedback,fuel_lower,plasma_projection;
        screened=false,complete_coolant=false,fuel_trace=nothing,thermal_trace=nothing)
    tol=1e-3
    gaps=String[]
    evidence=Dict{String,Any}("steady_gaps"=>gaps,"steady_rtol"=>tol,
        "start_s"=>w.time_start_s,"end_s"=>w.time_end_s,
        "cycle_gaps"=>String[])
    overlap=get(get(config,"l5_verification",Dict()),"steady_overlap",nothing)
    clocks=reactor_cycle_requests(config)
    warm=overlap===nothing ? (isempty(clocks) ? nothing : preheat_boundary(first(clocks))) :
        get(overlap,"preheat_end_s",nothing)
    if fuel_trace!==nothing && get(fuel_trace,:port_discrepancy,nothing)!==nothing
        evidence["fuel_refinement"]=Receipts.portable_mhd(fuel_trace.port_discrepancy)
    elseif overlap!==nothing && fuel_trace!==nothing && hasproperty(fuel_trace,:port_discrepancy)
        evidence["fuel_reference_pending"]=true
    end
    observed=kinetic_observation(w,warm)
    evidence["observation_start_s"]=observed.time_start_s
    spectra=get(w,:spectral_history,nothing)
    if spectra===nothing || get(spectra,"observed_steps",nothing)!=length(w.step_observations)
        push!(gaps,"incomplete binned kinetic trajectory")
    else
        evidence["kinetic_spectra"]=spectra
        if warm!==nothing
            isapprox(get(spectra,"observation_start_s",NaN),warm;rtol=1e-12,atol=0) &&
                get(spectra,"observation_steps",0)==length(observed.step_observations) ||
                push!(gaps,"missing post-preheat spectra")
        end
        0<=get(spectra,"maximum_drift",Inf)<=tol || push!(gaps,"binned thermal or fast distribution drift")
    end
    reactor_cycle_observations!(evidence,w,config,fuel_trace,thermal_trace,hybrid)
    if thermal_trace!==nothing
        haskey(get(config,"l5_verification",Dict()),"steady_overlap") ||
            push!(gaps,"declared thermal startup requires transient accounting")
        if isempty(reactor_cycle_requests(config))
            try
                evidence["thermal_window"]=reactor_thermal_cycle_audit(w,nothing,thermal_trace)
            catch err
                err isa Union{ArgumentError,DomainError,KeyError,DimensionMismatch} || rethrow()
                push!(gaps,"thermal trajectory: "*sprint(showerror,err))
            end
        end
    end
    first_J=Dict("plasma"=>w.initial_stored_energy_J)
    last_J=Dict("plasma"=>w.final_stored_energy_J)
    if screened
        push!(gaps,"screening boundary")
        push!(evidence["cycle_gaps"],"screening boundary")
    end
    declared=get(get(config,"run",Dict()),"duration_s",nothing)
    if !(iszero(w.time_start_s) && declared isa Real && isapprox(w.duration_s,declared;rtol=1e-12,atol=0))
        push!(gaps,"declared operating interval not covered")
        push!(evidence["cycle_gaps"],"declared operating interval not covered")
    end
    any(k->haskey(config,k),("radial_dynamics","cycle_evaluation","system_cycle","operating_cycle")) &&
        push!(gaps,"a cycle requires a transient state and recharge history")
    same_input=get(w,:fuel_input,nothing)
    if same_input===nothing || get(same_input,"same_task_inputs_verified",false)!==true
        push!(gaps,"unmatched fuel or actuator boundary")
        push!(evidence["cycle_gaps"],"unmatched fuel or actuator boundary")
    end
    if same_input isa AbstractDict
        if get(same_input,"source","")=="compiled_shell_cold_fuel_v1"
            try
                reactor_deuterium_supply!(evidence,w,config,warm)
            catch err
                err isa Union{ArgumentError,KeyError,DomainError,DimensionMismatch} || rethrow()
                msg="D supply: "*sprint(showerror,err)
                push!(gaps,msg);push!(evidence["cycle_gaps"],msg)
            end
        end
        neutral=neutral_transfer(w)
        if neutral!==nothing
            steps=observed.step_observations
            start=last(first(steps).shell_observations).neutral
            drift=maximum(abs(x-y)/max(abs(x),abs(y),floatmin(Float64)) for r in steps for i=1:2
                for (x,y) in zip(start[i].before,last(r.shell_observations).neutral[i].after))
            admitted=sum(last(r.shell_observations).neutral[2].admitted for r in steps)
            evidence["observation_valve_withdrawal_pairs"]=admitted
            valve=try
                reactor_valve_supply!(evidence,w,config,fuel_trace,warm)
            catch err
                err isa Union{ArgumentError,DomainError,KeyError,DimensionMismatch} || rethrow()
                msg="valve supply: "*sprint(showerror,err)
                push!(gaps,msg);push!(evidence["cycle_gaps"],msg)
                nothing
            end
            if valve===nothing
                requirement=isolated_valve_requirement(same_input["drives"]["atomic_gas"],w.time_start_s,
                    w.time_end_s,same_input["atomic_gas"]["initial_pairs"])
                evidence["isolated_valve"]=Receipts.portable_mhd(requirement)
                if requirement.limit=="unbounded"
                    msg="finite-time isolated tank depletion requires unbounded pumping speed per volume"
                    push!(gaps,msg);push!(evidence["cycle_gaps"],msg)
                end
                iszero(admitted) || push!(gaps,"finite neutral supply tank withdrawal without replenishment")
            end
            requests=reactor_cycle_requests(config)
            if !isempty(requests) && valve===nothing
                preheat=something(preheat_boundary(first(requests)),w.time_start_s)
                any(r->r.time_end_s>preheat && !iszero(last(r.shell_observations).neutral[2].admitted),
                    w.step_observations) && push!(evidence["cycle_gaps"],"finite D/T tank does not reset")
            end
            evidence["neutral_relative_drift"]=drift
            drift<=tol || push!(gaps,"finite neutral gas or wall storage drift")
        end
        beam=get(same_input,"atomic_beam",nothing)
        if beam isa AbstractDict && haskey(beam,"initial_inflight_J")
            flights=[last(r.shell_observations).flight for r in observed.step_observations]
            a=first(flights).initial
            all(s->abs(a-s.final)<=tol*max(a,s.final,floatmin(Float64)),flights) ||
                push!(gaps,"beam in-flight energy drift")
        end
    end
    if length(observed.step_observations)<2
        push!(gaps,"insufficient kinetic history")
    else
        measurement=kinetic_stationarity(observed)
        evidence["kinetics"]=Receipts.portable_mhd(merge(measurement,(;port_drift=coalesce(measurement.port_drift,"unmeasured"))))
        measurement.energy_turnovers>=1 || push!(gaps,"less than one plasma energy turnover")
        !ismissing(measurement.port_drift) && max(measurement.state_drift,measurement.port_drift,measurement.relative_storage_drift)<=tol ||
            push!(gaps,"kinetic states, ports or storage drift")
    end
    # The static material temperature and coolant enthalpy must be an
    # actual solution to the stationary equations for the measured load.
    field=plant.thermal
    residual=get(field,:relative_linear_residual,nothing)
    if residual!==nothing && isfinite(residual)
        evidence["thermal"]=Dict("relative_equation_residual"=>residual,
            "min_K"=>minimum(field.temperature_K),"max_K"=>maximum(field.temperature_K),
            "energy_defect"=>field.balance.relative_defect,"coolant_enthalpy_W"=>field.outlet_enthalpy_rise_W)
    end
    residual!==nothing && 0<=residual<1e-6 && field.balance.relative_defect<1e-6 &&
        all(x->isfinite(x) && x>0,field.temperature_K) && complete_coolant ||
        push!(gaps,"thermal steady solution or complete supply and return missing")
    plant.power.bop_feasible && plant.power.balance.relative_defect<1e-6 &&
        plant.balance.relative_defect<1e-6 || push!(gaps,"incomplete thermal to electric balance")
    stationary=get(plant.fuel,:stationary,nothing)
    if stationary!==nothing && plasma_projection!==nothing
        evidence["fuel"]=Dict{String,Any}("pools_kg"=>stationary.inventory_kg,"scope"=>"full_window",
            "start_s"=>w.time_start_s,"end_s"=>w.time_end_s,
            "relative_rate_residual"=>stationary.maximum_relative_rate_residual,
            "plasma_projection_difference"=>plasma_projection.relative_difference)
        if fuel_trace!==nothing && hasproperty(fuel_trace.model,:residence_s)
            times=collect(fuel_trace.model.residence_s)
            evidence["fuel"]["residence_s"]=times
            evidence["fuel"]["residence_intervals"]=w.duration_s./times
            warm===nothing && (evidence["fuel"]["observed_residence_intervals"]=w.duration_s./times)
            evidence["fuel"]["residence_order"]=["plasma","exhaust","blanket_extraction","processing"]
        end
    end
    warmed=overlap!==nothing && haskey(overlap,"preheat_end_s")
    warmed || stationary!==nothing && stationary.sustainable && fuel_lower!==nothing && fuel_lower.sustainable &&
        plasma_projection!==nothing && plasma_projection.relative_difference<=tol ||
        push!(gaps,"six-pool inventory unavailable, unsustainable or inconsistent with the plasma")
    if overlap===nothing || fuel_trace===nothing || !haskey(evidence,"thermal_window")
        push!(gaps,"missing direct thermal and six-pool residence overlap")
    end
    if overlap!==nothing && fuel_trace!==nothing
        try
            inventory=get(config["l5_verification"],"fuel_cycle",Dict())
            fuel=reactor_direct_inventory(w,fuel_trace,overlap,inventory;with_trace=true)
            direct=fuel.result
            evidence["direct_inventory"]=direct
            measured_span=w.time_end_s-get(overlap,"preheat_end_s",w.time_start_s)
            direct["observation_supply_interval"]["actual_feed_in_interval"] ||
                push!(gaps,"observed tritium feed outside necessary supply interval or neutral reset unresolved")
            direct["observed_residence_intervals"]=measured_span./collect(fuel_trace.model.residence_s)
            minimum(direct["observed_residence_intervals"])>=1 ||
                push!(gaps,"steady measurement shorter than fuel residence")
            direct["maximum_plasma_defect"]<=tol && direct["maximum_atomic_relative_defect"]<1e-12 &&
                direct["continuous_supply_established"] || push!(gaps,"direct six-pool and plasma trajectory disagree")
            # A failed thermal solve cannot certify overlap. Keep the
            # independently driven isotope trajectory and its checkpoint.
            duty_trace=fuel_trace
            if warmed
                duty=reactor_observed_duty(w,fuel_trace,overlap,fuel)
                supply=Receipts.portable_mhd(duty.supply)
                evidence["observed_fuel_duty"]=supply
                supply["observed_residence_intervals"]=direct["observed_residence_intervals"]
                supply["residence_s"]=collect(duty.observed.residence_s)
                supply["residence_order"]=["plasma","exhaust","blanket_extraction","processing"]
                observed_duty_sustainable(supply) && supply["relative_difference"]<=tol ||
                    push!(gaps,"observed nominal or lower fuel duty, startup or plasma projection fails")
                duty_trace=merge(fuel_trace,(;model=duty.observed))
            end
            if haskey(evidence,"thermal_window") && warmed
                hybrid!==nothing && hasproperty(hybrid,:field_history) ||
                    throw(ArgumentError("missing steady magnetic history"))
                evidence["preheat_account"]=steady_preheat_account(evidence,w,hybrid.field_history,overlap["preheat_end_s"];fuel,services=thermal_trace.services)
            end
            if haskey(evidence,"thermal_window")
                verified=reactor_steady_overlap(w,duty_trace,evidence["thermal_window"],field,overlap,fuel)
                evidence["steady_overlap"]=verified
                verified["model_contract_numerical_verified"] || push!(gaps,"direct residence overlap exceeds bounds")
            end
        catch err
            err isa Union{ArgumentError,DomainError,KeyError,DimensionMismatch} || rethrow()
            push!(gaps,"steady overlap: "*sprint(showerror,err))
        end
    end
    feedback.converged || push!(gaps,"unconverged pressure and field feedback")
    if hybrid===nothing || !hasproperty(hybrid,:field_history)
        push!(gaps,"missing magnetic and fluid history")
    else
        h=hybrid.field_history
        coverage=length(h.magnetic_J)==hybrid.steps+1 && length(h.fluid_drift)==hybrid.steps &&
            iszero(w.time_start_s) && isapprox(h.step_s*hybrid.steps,w.time_end_s;rtol=1e-12,atol=0)
        cut=warm===nothing || !coverage ? 0 : preheat_integer_steps(warm,h.step_s)
        coverage &= cut<hybrid.steps
        fluid=coverage ? view(h.fluid_drift,cut+1:hybrid.steps) : nothing
        evidence["magnetic"]=Dict{String,Any}("end_s"=>hybrid.duration_s,"stored_J"=>h.magnetic_J,
            "fluid_solver"=>String(get(hybrid,:fluid_solver,:ssp_rk3)),
            "observation_start_s"=>cut*h.step_s,
            "maximum_fluid_drift"=>coverage ? maximum(fluid) : "unavailable","covers_window"=>coverage,
            "scope"=>"background plus perturbation on the cylindrical CT grid")
        if hasproperty(hybrid,:birth_feedback)
            evidence["magnetic"]["alpha_birth_feedback"]=Receipts.portable_mhd(hybrid.birth_feedback)
            evidence["magnetic"]["alpha_birth_injections"]=Receipts.portable_mhd(hybrid.injections)
        end
        if coverage
            first_J["field"]=first(h.magnetic_J)
            last_J["field"]=last(h.magnetic_J)
            magnetic=view(h.magnetic_J,cut+1:length(h.magnetic_J))
            field_swing=maximum(magnetic)-minimum(magnetic)
            field_swing<=tol*observed.duration_s*observed.window_throughput_W || push!(gaps,"magnetic energy drift")
        else
            push!(gaps,"magnetic observation does not cover the kinetic window")
        end
        coverage && h.constant_drive && hybrid.audit.passed && maximum(fluid)<=tol ||
            push!(gaps,"force, fluid or drive history is not stationary")
    end
    requests=reactor_cycle_requests(config)
    if !isempty(requests) && haskey(first(requests),"preheat_cycles")
        try
            if preheat_boundary(first(requests))!==nothing
                thermal_trace===nothing && throw(ArgumentError("missing thermal services"))
                evidence["preheat_account"]=reactor_preheat_account(evidence,first(requests);services=thermal_trace.services)
            end
        catch err
            err isa Union{ArgumentError,KeyError,DimensionMismatch} || rethrow()
            push!(evidence["cycle_gaps"],"preheat: "*sprint(showerror,err))
        end
    end
    if !isempty(requests)
        heat=get(evidence,"thermal_cycle",Dict())
        all(k->haskey(evidence,k),("preheat_account","periodic_fuel_start",
            "sampling_lower_periodic_start","joint_lower_periodic_start")) &&
            haskey(heat,"periodic_start") && get(evidence["preheat_account"],"observation_cycles",0)>=2 ||
            push!(evidence["cycle_gaps"],"missing installed startup and same-phase handoffs for two observed periods")
    end
    power=plant.power
    static=reactor_electric_inventory(power.gross_electric_W,power.loads,w.duration_s,first_J,last_J)
    if thermal_trace===nothing
        evidence["electric_inventory"]=static
    else
        evidence["stationary_electric_diagnostic"]=static
        transient=get(evidence,"thermal_window",get(evidence,"thermal_cycle",nothing))
        if transient!==nothing && transient["all_electric_steps"]
            phases=transient["phases"]
            loads=keys(first(phases)["loads_J"])
            all(q->keys(q["loads_J"])==loads,phases) || throw(ArgumentError("inconsistent phase services"))
            measured=Dict(k=>sum(q["loads_J"][k] for q in phases)/w.duration_s for k in loads)
            gross=sum(q["gross_J"] for q in phases)/w.duration_s
            inventory=reactor_electric_inventory(gross,measured,w.duration_s,first_J,last_J;
                integrated_changes_J=merge(Dict("warm_plant"=>transient["storage_change_J"]),
                    get(transient,"service_changes_J",Dict{String,Float64}())))
            check_phase_inventory(phases,inventory,w.time_start_s,w.time_end_s)
            if haskey(evidence,"phase_meters")
                check_phase_inventory(evidence["phase_meters"]["phases"],inventory,w.time_start_s,w.time_end_s)
            end
            inventory["grid_import_J"]=sum(r["grid_import_J"] for r in phases)
            inventory["grid_export_J"]=sum(r["grid_export_J"] for r in phases)
            inventory["conversion_basis"]=transient["scope"]
            evidence["electric_inventory"]=inventory
        else
            evidence["electric_inventory"]=Dict("status"=>"unknown","reason"=>"incomplete transient electric history")
        end
    end
    evidence
end

# Integrate plant exports, external heat losses and each actual store on the
# burn clock. The thermal and kinetic control volumes share the primary
# heat transfer, so it never appears a second time as useful generation.
function reactor_thermal_powers!(powers,evidence,duration)
    haskey(evidence,"stationary_electric_diagnostic") || return
    history=get(evidence,"thermal_window",get(evidence,"thermal_cycle",nothing))
    if history===nothing || !history["all_electric_steps"]
        gaps=history===nothing ? filter(s->startswith(s,"thermal trajectory:") || startswith(s,"thermal cycle:"),
            vcat(get(evidence,"steady_gaps",String[]),get(evidence,"cycle_gaps",String[]))) :
            get(history,"electric_gaps",String[])
        detail=isempty(gaps) ? "" : ": "*first(gaps)
        throw(ArgumentError("declared thermal trajectory lacks measured electric ports"*detail))
    end
    phases=history["phases"]
    isempty(phases) && throw(ArgumentError("no measured thermal interval"))
    inventory=evidence["electric_inventory"]
    energy(k)=sum(p[k] for p in phases)
    changes=Dict("warm_plant"=>energy("storage_change_J"))
    if haskey(history,"service_changes_J")
        interval=service_interval_changes(phases)
        for key in keys(first(phases)["services"]["storage_J"])
            changes[key]=key=="cold" ? interval.cold_J : interval.changes[key]
        end
    end
    gross=energy("gross_J")
    used=sum(sum(values(p["loads_J"])) for p in phases)
    same(a,b)=isapprox(a,b;rtol=1e-12,atol=0)
    same(gross,inventory["gross_J"]) && same(used,inventory["recirculating_J"]) &&
        same(last(phases)["end_s"]-first(phases)["start_s"],duration) ||
        throw(ArgumentError("transient electric meters do not match the audit clock or totals"))
    powers["plant/gross_electric"]=-gross/duration
    powers["plant/recirculating_electric"]=used/duration
    powers["plant/plant_rejected_heat"]=-energy("rejected_J")/duration
    powers["plant/thermal_boundary_loss"]=-energy("thermal_loss_J")/duration
    # Keep signed transfers out of the plasma/plant flow network to the
    # measured stores. Cold storage is heat here, not the work to recharge.
    for (k,change) in changes
        powers["storage/"*k]=-change/duration
    end
    history["integrated_physical_store_changes_J"]=changes
end

"""Reconcile the measured pump draw with the solved duct heat and exterior work.
The external pipe allowance is conditional on the declared flow and field
envelope. It is not a bound on the uncertainty of the entire plant.
"""
function reactor_pump_measurements(h,exterior_W,allowance_W,efficiency,electric_W,warm_loops;
        complete_supply_return)
    joule=sum(h.joule_heat_W)
    viscous=sum(h.viscous_heat_W)
    all(x->isfinite(x) && x>=0,(joule,viscous,h.hydraulic_power_W,exterior_W,allowance_W,electric_W)) &&
        0<efficiency<=1 || throw(ArgumentError("invalid coolant power measurements"))
    isapprox(joule+viscous,h.hydraulic_power_W;rtol=1e-12) ||
        throw(ArgumentError("duct dissipation differs from the embedded hydraulic work"))
    isapprox(h.hydraulic_power_W+exterior_W,efficiency*electric_W;rtol=1e-12) ||
        throw(ArgumentError("metered pump draw differs from total hydraulic work"))
    report=Dict{String,Any}("complete_supply_return"=>complete_supply_return,
        "internal_work_W"=>h.hydraulic_power_W,"internal_joule_heat_W"=>joule,
        "internal_viscous_heat_W"=>viscous,"external_work_W"=>exterior_W,
        "pump_efficiency"=>efficiency,"measured_electric_W"=>electric_W)
    if warm_loops!==nothing
        for b in warm_loops.loops
            legs=(b.supply,b.return_pipe)
            nominal=b.volume_flow_m3_s*sum(p.nominal_pressure_drop_Pa for p in legs)+b.balancing_loss_W
            extra=b.volume_flow_m3_s*sum(p.magnetic_allowance_Pa+p.minor_allowance_Pa for p in legs)
            isapprox(nominal,b.nominal_W;rtol=1e-12) && isapprox(extra,b.allowance_W;rtol=1e-12) ||
                throw(ArgumentError("supply and return losses differ from the external work"))
        end
        warm_loops.nominal_W<=exterior_W && warm_loops.allowance_W<=allowance_W ||
            throw(ArgumentError("coolant return work or its allowance was omitted"))
        report["warm_loops"]=Receipts.portable_mhd(warm_loops.loops)
    end
    if complete_supply_return
        report["external_pipe_allowance_W"]=allowance_W
        report["external_pipe_electric_allowance_W"]=allowance_W/efficiency
        report["allowance_scope"]="specified exterior pressure and magnetic envelope only"
    end
    report
end

function reactor_measured_power(audit,plant)
    e=audit.operation_evidence
    e!==nothing && haskey(e,"stationary_electric_diagnostic") || return plant.power
    m=e["electric_inventory"]
    duration=e["end_s"]-e["start_s"]
    loads=Dict(k=>v/duration for (k,v) in m["loads_J"])
    inputs=m["recirculating_J"]
    diagnostic=inputs>0 ? m["finite_net_J"]/inputs : nothing
    # Reuse the equipment service definitions and their signs. An unknown
    # or missing service cannot be filled from the stationary solution.
    p=plant.power
    history=get(e,"thermal_window",get(e,"thermal_cycle",Dict()))
    definitions=copy(p.electric_boundaries)
    expected=Set(keys(p.loads))
    if haskey(loads,"shaft_recharge")
        all(haskey(get(q,"services",Dict()),"shaft_meters_J") && haskey(q["loads_J"],"shaft_recharge")
            for q in history["phases"]) && !isempty(history["phases"]) ||
            throw(ArgumentError("shaft recharge requires independent motor measurements"))
        push!(expected,"shaft_recharge")
        definitions["shaft_recharge"]=Dict("domain"=>"electric")
    end
    Set(keys(loads))==expected || throw(ArgumentError("transient power port set changed"))
    definition=merge(p.definition,Dict("recirculating_inputs"=>sort!(collect(expected))))
    boundaries=Dict(k=>merge(v,Dict("energy_input_J"=>k=="gross_generation" ? 0. : loads[k],
        "energy_output_J"=>k=="gross_generation" ? m["gross_J"]/duration : 0.)) for (k,v) in definitions)
    (;loads,gross_electric_W=m["gross_J"]/duration,recirculating_electric_W=inputs/duration,
        net_electric_W=m["finite_net_J"]/duration,diagnostic_Q_eng=diagnostic,
        electric_boundaries=boundaries,definition,bop_feasible=history["all_electric_steps"])
end

function reactor_engineering_gain(audit,plant;p=reactor_measured_power(audit,plant))
    p.bop_feasible || return p.Q_eng
    evidence=audit.operation_evidence
    duration=evidence["end_s"]-evidence["start_s"]
    definition=copy(p.definition)
    definition["basis"]="integrated gross output and complete plant services over the independently audited L5 window"
    inputs=definition["recirculating_inputs"]
    boundaries=Dict(k=>merge(v,Dict("energy_input_J"=>v["energy_input_J"]*duration,
        "energy_output_J"=>v["energy_output_J"]*duration)) for (k,v) in p.electric_boundaries)
    uses=Dict(k=>k in inputs ? "input" : "useful_output" for k in keys(boundaries))
    energy=Dict("operating_regime"=>audit.operating_regime,
        "status"=>reactor_ledger_conserves(audit.ledger) ? "computed" : "balance_failed",
        "balance_defect_J"=>audit.balance.defect)
    gain=FusionConceptStage01.Accounting.system_engineering_gain(energy,boundaries,definition;uses)
    merge(gain,Dict("operating_regime"=>audit.operating_regime,"window_duration_s"=>duration))
end

# Preserve the actual phase integrals for the next resolution. The static
# plant observation remains available to winding and no-history diagnostics.
# Bound the measured departure from repeated phase forcing separately
# on every bus. Take absolute values before summing across steps, so
# a generator surplus cannot offset refrigerator or recharge errors.
function reactor_periodic_bands(history)
    rows=history["phases"]
    length(rows)%4==0 && length(rows)>=12 || throw(ArgumentError("incomplete periodic electric history"))
    proof=history["periodic_start"]
    n=length(rows)÷4
    ref=proof["reference_cycle"]
    ref isa Integer && 2<=ref<=n-1 || throw(ArgumentError("missing two observed electric periods"))
    all(r["cycle"]==cld(i,4) for (i,r) in pairs(rows)) ||
        throw(ArgumentError("discontinuous electric cycles"))
    observed_cycles=n-ref+1
    bands=Dict{String,Float64}()
    for phase in 1:4
        steps=[r["service_steps"] for r in rows[4*(ref-1)+phase:4:end]]
        all(x->length(x)==length(first(steps))>0,steps) || throw(ArgumentError("different electric sampling grids"))
        for j in eachindex(first(steps))
            samples=[s[j] for s in steps]
            loads=keys(first(samples)["loads_J"])
            all(x->keys(x["loads_J"])==loads && x["dt_s"]==first(samples)["dt_s"],samples) ||
                throw(ArgumentError("different electric ports or step sizes"))
            for k in ("gross_generation",loads...)
                low,high=extrema(k=="gross_generation" ? s["gross_J"] : s["loads_J"][k] for s in samples)
                bands[k]=get(bands,k,0.)+observed_cycles*(high-low)
            end
        end
    end
    # Price unresolved warm energy at unity conversion. Service residuals
    # are normalized by actual throughput, not stored energy.
    warm=n*proof["warm_residual_J"]
    shaft=sum(abs(v) for r in rows for (k,v) in r["services"]["inputs_J"] if k!="cold")
    cold=sum(r["loads_J"]["cryogenic_refrigeration"] for r in rows)
    bands["gross_generation"]+=warm+shaft*maximum(values(proof["loop_relative_residuals"]))
    bands["cryogenic_refrigeration"]+=cold*proof["cold_relative_residual"]
    bands
end

# Keep the same atomic flight steps that entered the kinetic solve. Across
# a phase cut, in-flight energy is transferred, never paid for twice.
function reactor_beam_phases(w,rows)
    input=get(w,:fuel_input,nothing)
    beam=input isa AbstractDict ? get(input,"atomic_beam",nothing) : nothing
    beam isa AbstractDict && haskey(beam,"initial_inflight_J") || return nothing
    steps=w.step_observations
    cursor=1
    eta=input["drives"]["atomic_beam"]["wall_plug_efficiency"]
    isfinite(eta) && 0<eta<=1 || throw(ArgumentError("invalid beam supply efficiency"))
    aligned(x,y)=isapprox(x,y;rtol=1e-12,atol=0)
    result=NamedTuple[]
    last_energy=beam["initial_inflight_J"]
    for r in rows
        lo=cursor
        lo<=length(steps) && aligned(steps[lo].time_start_s,r["start_s"]) ||
            throw(ArgumentError("beam phase start mismatch"))
        incident=captured=transmitted=returned=0.
        while cursor<=length(steps)
            s=steps[cursor]
            s.time_end_s<=r["end_s"] || aligned(s.time_end_s,r["end_s"]) || break
            flight=last(s.shell_observations).flight
            aligned(flight.initial,last_energy) &&
                (cursor==1 || aligned(steps[cursor-1].time_end_s,s.time_start_s)) ||
                throw(ArgumentError("discontinuous beam flight"))
            incident+=flight.incident
            captured+=flight.total
            transmitted+=flight.transmitted
            returned+=s.heat.return_J
            last_energy=flight.final
            cursor+=1
        end
        lo<cursor && aligned(steps[cursor-1].time_end_s,r["end_s"]) ||
            throw(ArgumentError("beam phase end mismatch"))
        initial=last(steps[lo].shell_observations).flight.initial
        abs(incident+initial-captured-transmitted-last_energy)<=1e-10*max(incident+initial,floatmin(Float64)) ||
            throw(ArgumentError("beam phase energy mismatch"))
        push!(result,(;incident,captured,transmitted,initial,final=last_energy,supply=incident/eta,returned))
    end
    cursor==length(steps)+1 && aligned(last_energy,beam["final_inflight_J"]) &&
        aligned(sum(p.supply for p in result),w.duration_s*beam["wall_plug_W"]) ||
        throw(ArgumentError("beam and plant clocks differ"))
    result
end

function reactor_trace_observation(audit,w,subject,geometry)
    e=audit.operation_evidence
    e===nothing && return nothing
    cycle=haskey(e,"thermal_cycle")
    h=get(e,cycle ? "thermal_cycle" : "thermal_window",nothing)
    h===nothing && return nothing
    get(h,"all_electric_steps",false) || return nothing
    m=e["electric_inventory"]
    rows=h["phases"]
    check_phase_inventory(rows,m,w.time_start_s,w.time_end_s)
    phases=[(;start_s=r["start_s"],end_s=r["end_s"],cycle=r["cycle"],phase=r["phase"],
        services=get(r,"services",nothing),
        gross_J=r["gross_J"],loads_J=copy(r["loads_J"]),grid_import_J=r["grid_import_J"],
        grid_export_J=r["grid_export_J"],source_J=r["source_J"],storage_J=r["storage_change_J"],
        outlet_J=r["outlet_enthalpy_J"],loss_J=r["thermal_loss_J"]) for r in rows]
    meters=get(e,"phase_meters",Dict())
    period_debits=cycle && get(meters,"status",nothing)=="reconciled" &&
        isempty(get(meters,"unmetered",["missing"])) ?
        [r["minimum_recharge_J"] for r in meters["cycles"]] : Float64[]
    history=if haskey(h,"periodic_start")
        fuel_rows=get(get(e,"tritium_cycle",Dict()),"phases",[])
        (;periodic=(;bands_J=reactor_periodic_bands(h),closed=audit.operating_regime=="closed_cycle",
            tolerance=h["reset_tolerance"],fuel_rows,
            preheat=haskey(e,"preheat_account"),fuel=get(e,"periodic_fuel_start",nothing),
            lower=get(e,"sampling_lower_periodic_start",nothing),
            joint=get(e,"joint_lower_periodic_start",nothing),service=h["periodic_start"]))
    else
        (;)
    end
    beam=reactor_beam_phases(w,rows)
    support=if !cycle && get(e,"unpaired_fuel_baseline",false)
        overlap=e["steady_overlap"]
        (;unpaired=(;fuel=overlap["fuel"],physical=overlap["effective_port_errors_atoms_s"],
            neutral=overlap["effective_neutral_error_atoms_s"]))
    else
        (;)
    end
    observed=get(get(e,"preheat_account",Dict()),"observation_cycles",nothing)
    preheat_cycles=cycle && observed!==nothing ? length(rows)÷4-observed : 0
    (;subject,geometry,cycle,phases,period_debits,history...,beam,support...,preheat_cycles,
        operating_regime=get(audit,:operating_regime,"finite_window"),step_s=w.integration_step_s,
        start_s=w.time_start_s,end_s=w.time_end_s,changes_J=copy(m["store_changes_J"]),
        depletion_J=m["minimum_recharge_J"],mapped_defect=h["mapped_heat_defect"],
        step_defect=h["maximum_step_balance_defect"])
end

# Compare independent half-step solutions on common phase boundaries.
# Use physical stores and integrated transfers, never per-grid node indexes.
function periodic_pair_defect(fine,coarse)
    a,b=fine.periodic,coarse.periodic
    length(a.fuel_rows)==length(b.fuel_rows)==length(fine.phases)==length(coarse.phases)>0 &&
        a.tolerance==b.tolerance && 0<a.tolerance<=1e-2 ||
        throw(ArgumentError("unmatched periodic inventory histories"))
    rel(x,y)=abs(x-y)/max(abs(x),abs(y),floatmin(Float64))
    a.service["dispatch"]==b.service["dispatch"] || throw(ArgumentError("changed dispatch law"))
    worst=rel(a.service["lift_duty"],b.service["lift_duty"])
    u,v=a.service["generator_duty"],b.service["generator_duty"]
    keys(u)==keys(v) || throw(ArgumentError("changed generator channels"))
    for key in keys(u)
        worst=max(worst,rel(u[key],v[key]))
    end
    for (u,v) in ((a.fuel,b.fuel),(a.lower,b.lower),(a.joint,b.joint))
        x,y=u["initial_kg"],v["initial_kg"]
        length(x)==length(y)==6 && all(z->isfinite(z)&&z>0,[x;y]) ||
            throw(ArgumentError("missing positive periodic inventories"))
        worst=max(worst,maximum(rel.(x,y)),rel(u["initial_pumped_kg"],v["initial_pumped_kg"]),
            rel(u["minimum_reserve_kg"],v["minimum_reserve_kg"]))
    end
    for (p,q,f,g) in zip(fine.phases,coarse.phases,a.fuel_rows,b.fuel_rows)
        for (r,x) in ((p,f),(q,g))
            x["phase"]==r.phase && x["cycle"]==r.cycle && rel(x["start_s"],r.start_s)<=1e-12 &&
                rel(x["end_s"],r.end_s)<=1e-12 || throw(ArgumentError("phase and fuel meters are misaligned"))
        end
        for k in ("initial_pools_kg","pools_kg")
            length(f[k])==length(g[k])==6 || throw(ArgumentError("incomplete six-pool history"))
            worst=max(worst,maximum(rel.(f[k],g[k])))
        end
        for k in ("initial_pumped_in_exhaust_kg","pumped_in_exhaust_kg","feed_atoms","pumped_atoms",
                "lost_atoms","burned_atoms","bred_atoms","exhaust_to_processing_kg","processing_to_reserve_kg")
            worst=max(worst,rel(f[k],g[k]))
        end
        for k in ("initial_state","final_state")
            u,v=p.services[k],q.services[k]
            keys(u)==keys(v) || throw(ArgumentError("service state channels differ"))
            worst=max(worst,maximum(rel(u[key],v[key]) for key in keys(u)))
        end
    end
    worst<=a.tolerance || throw(ArgumentError("periodic half-step inventory or transfer defect $worst"))
    worst
end

# Propagate an outer interval of feasible endpoint derivatives. On a
# segment of length h with fixed endpoint derivatives p,q, the greatest
# admissible derivative is min(L,p+M*t,q+M*(h-t)). Its integral is
# increasing in p and q. The lower limit follows by reflection. Using
# the entire preceding reachable set catches incompatible multi-knot
# responses even when every pair of adjacent secants separately fits.
function check_response_derivatives(widths,slopes,first_bound,M)
    T=Rational{BigInt}
    if iszero(M)
        all(==(first(slopes)),slopes) || throw(ArgumentError("nonlinear response at zero curvature"))
        return
    end
    # A segment average differs from either endpoint by at most Mh/2.
    L=first_bound===nothing ? maximum(abs.(slopes).+M.*widths./2) : T(first_bound)
    a,b=-L,L
    for (h,s) in zip(widths,slopes)
        u,v=max(-L,a-M*h),min(L,b+M*h)
        function lower_endpoint(lo,hi,right,area)
            function reaches(q)
                p=min(right,q+M*h)
                t=(M*h+q-p)/(2M)
                # Integrate each rising flank, clipping at L.
                flank(x,d)=let r=min(d,(L-x)/M)
                    x*r+M*r^2/2+L*(d-r)
                end
                flank(p,t)+flank(q,h-t)>=area
            end
            reaches(hi) || throw(ArgumentError("unreachable response derivative"))
            reaches(lo) && return lo
            # Keep the infeasible side. Truncation can lose a rejection
            # but cannot exclude a realizable derivative. Limit rational
            # denominator growth by directed rounding between segments.
            for _ in 1:64
                mid=(lo+hi)/2
                if reaches(mid)
                    hi=mid
                else
                    lo=mid
                end
            end
            rounded=Float64(lo,RoundDown)
            isfinite(rounded) ? T(rounded) : lo
        end
        a,b=lower_endpoint(u,v,b,s*h),-lower_endpoint(-v,-u,-a,-s*h)
        a<=b || throw(ArgumentError("inconsistent shared response derivatives"))
    end
end

# Each absolute difference is taken before summing across phases or buses.
# Interpolate signed deviations on a common scalar domain. For a
# Lipschitz function the chord remainder is <= L h/2; with |f''|<=M
# it is <= M h²/8. The constants must be independently justified,
# not estimated from secants. Missing bounds give only point support.
function response_envelope(x,y;first_bound=nothing,second_bound=nothing)
    T=Rational{BigInt}
    number=FusionConceptStage01.card_number
    x isa Union{AbstractVector,Tuple} && y isa Union{AbstractVector,Tuple} &&
        length(x)==length(y)>=2 && all(number,x) && all(number,y) ||
        throw(ArgumentError("invalid response grid"))
    knots=T.(collect(x))
    widths=diff(knots)
    all(>(0),widths) || throw(ArgumentError("unordered response grid"))
    for u in (first_bound,second_bound)
        u===nothing || (number(u) && u>=0) || throw(ArgumentError("invalid derivative bound"))
    end
    vals=T.(collect(y))
    lo,hi=extrema(vals)
    discrete=first_bound===second_bound===nothing
    if !discrete
        slopes=diff(vals)./widths
        second_bound===nothing || check_response_derivatives(widths,slopes,first_bound,T(second_bound))
        for j in eachindex(widths)
            h=widths[j]
            a,b=vals[j],vals[j+1]
            top=bottom=nothing
            if first_bound!==nothing
                span=T(first_bound)*h
                abs(b-a)<=span || throw(ArgumentError("Lipschitz bound contradicts samples"))
                top=(a+b+span)/2
                bottom=(a+b-span)/2
            end
            if second_bound!==nothing
                M=T(second_bound)
                # Maximize chord + M*h^2*u*(1-u)/2 including its vertex.
                k=M*h^2/2
                function peak(p,q)
                    iszero(k) && return max(p,q)
                    u=clamp((q-p+k)/(2k),zero(T),one(T))
                    p+(q-p)*u+k*u*(1-u)
                end
                high=peak(a,b)
                low=-peak(-a,-b)
                top=top===nothing ? high : min(top,high)
                bottom=bottom===nothing ? low : max(bottom,low)
            end
            lo=min(lo,bottom)
            hi=max(hi,top)
        end
    end
    (;lo=Plant.electric_endpoint(lo,RoundDown),hi=Plant.electric_endpoint(hi,RoundUp),
        scope=discrete ? "discrete_support_only" : "conditional_continuous")
end

function shared_electric_bands(trace,terms,ports)
    # A table coordinate is shared across modules, ports and time. Retain
    # unsigned port budgets as well as the signed joint response of the bus.
    T=Rational{BigInt}
    up(x)=Plant.electric_endpoint(x,RoundUp)
    seen=Set{Tuple{String,String,String,Int}}()
    grids=Dict{String,Vector{T}}()
    groups=Dict{String,Vector{Any}}()
    sources=Dict{String,Dict{String,Float64}}()
    total=Dict{String,Float64}()
    joint=Dict{String,Any}()
    scope=isempty(terms) ? "discrete_support_only" : "conditional_continuous"
    for t in terms
        key=t["table_sha256"]
        port=t["port"]
        w=t["window"]
        key isa AbstractString && occursin(r"^[0-9a-f]{64}\z",key) && port in ports &&
            all(k->t[k] isa AbstractString && !isempty(strip(t[k])),("module","basis")) &&
            w isa Integer && !(w isa Bool) && 1<=w<=length(trace.phases) ||
            throw(ArgumentError("unbound electric uncertainty"))
        id=(key,strip(t["module"]),port,w)
        id in seen && throw(ArgumentError("repeated electric source, module, port and phase"))
        push!(seen,id)
        phase=trace.phases[w]
        all(FusionConceptStage01.card_number,(t["start_s"],t["end_s"])) &&
            phase.start_s<phase.end_s && (phase.start_s,phase.end_s)==(t["start_s"],t["end_s"]) ||
            throw(ArgumentError("wrong electric uncertainty clock"))
        x=t["coordinates"]
        first_bound=get(t,"lipschitz_W",nothing)
        second_bound=get(t,"curvature_W",nothing)
        interval=response_envelope(x,t["delta_W"];first_bound,second_bound)
        knots=T.(collect(x))
        get!(grids,key,knots)==knots || throw(ArgumentError("incompatible common response grid"))
        interval.scope=="discrete_support_only" && (scope=interval.scope)
        dt=T(phase.end_s)-T(phase.start_s)
        joules=max(abs(T(interval.lo)),abs(T(interval.hi)))*dt
        by_port=get!(sources,key,Dict{String,Float64}())
        by_port[port]=up(T(get(by_port,port,0.))+joules)
        sign=port=="gross_generation" ? 1 : -1
        push!(get!(groups,key,Any[]),(;dt,sign,t,interval))
    end
    for (key,rows) in groups
        # With mixed derivative information, a sum of pointwise interval
        # enclosures still covers the interior. Never infer independence.
        net=zeros(T,length(grids[key]))
        for r in rows
            net.+=r.sign*r.dt.*T.(collect(r.t["delta_W"]))
        end
        bound(k)=all(r->get(r.t,k,nothing)!==nothing,rows) ?
            sum(r.dt*T(r.t[k]) for r in rows) : nothing
        first_bound=bound("lipschitz_W")
        second_bound=bound("curvature_W")
        if first_bound===second_bound===nothing && all(r->r.interval.scope=="conditional_continuous",rows)
            lower=sum(r.dt*(r.sign>0 ? T(r.interval.lo) : -T(r.interval.hi)) for r in rows)
            upper=sum(r.dt*(r.sign>0 ? T(r.interval.hi) : -T(r.interval.lo)) for r in rows)
            joint[key]=(;lo=Plant.electric_endpoint(lower,RoundDown),hi=up(upper),scope="conditional_continuous")
        else
            joint[key]=response_envelope(grids[key],net;first_bound,second_bound)
        end
    end
    for values_J in values(sources), (port,value) in values_J
        total[port]=up(T(get(total,port,0.))+T(value)/(T(trace.end_s)-T(trace.start_s)))
    end
    (;sources_J=sources,net_response_J=joint,additional_W=total,scope)
end

# Paired numerical envelope without a convergence-order assumption.
function reactor_meter_pair(fine,coarse,required)
    valid(x)=FusionConceptStage01.card_number(x) && x>=0
    same(a,b)=isapprox(a,b;rtol=1e-12,atol=0)
    fine.subject==coarse.subject && fine.geometry==coarse.geometry && fine.cycle==coarse.cycle &&
        same(fine.start_s,coarse.start_s) && same(fine.end_s,coarse.end_s) &&
        0<fine.step_s<coarse.step_s && length(fine.phases)==length(coarse.phases)>0 ||
        throw(ArgumentError("unmatched electric refinement subject, regime or clock"))
    fine.cycle && !same(2fine.step_s,coarse.step_s) &&
        throw(ArgumentError("periodic review requires a half step"))
    dt=fine.end_s-fine.start_s
    !isempty(required) && allunique(required) && !("gross_generation" in required) ||
        throw(ArgumentError("electric loads must be distinct from each other and generation"))
    ports=union(Set(required),Set(["gross_generation"]))
    keys(fine.changes_J)==keys(coarse.changes_J) ||
        throw(ArgumentError("refined stores differ"))
    for x in (fine,coarse)
        all(k->haskey(x.changes_J,k),("plasma","field","warm_plant")) &&
            all(FusionConceptStage01.card_number,values(x.changes_J)) && valid(x.depletion_J) ||
            throw(ArgumentError("missing energy inventory"))
        0<=x.mapped_defect<1e-12 && 0<=x.step_defect<1e-6 ||
            throw(ArgumentError("unresolved thermal integration error"))
        t=x.start_s
        for r in x.phases
            same(r.start_s,t) && r.end_s>r.start_s && Set(keys(r.loads_J))==Set(required) &&
                all(valid,values(r.loads_J)) && all(valid,(r.gross_J,r.grid_import_J,r.grid_export_J)) ||
                throw(ArgumentError("missing or invalid phase meter"))
            t=r.end_s
            draw=sum(values(r.loads_J))
            check_grid_exchange(r.gross_J,draw,r.grid_import_J,r.grid_export_J)
            residual=abs(r.source_J-r.outlet_J-r.loss_J-r.storage_J)
            residual<=1e-6max(abs(r.source_J),abs(r.outlet_J),abs(r.loss_J),abs(r.storage_J)) ||
                throw(ArgumentError("thermal phase balance differs"))
        end
        same(t,x.end_s) && same(sum(r.storage_J for r in x.phases),x.changes_J["warm_plant"]) ||
            throw(ArgumentError("thermal inventory or coverage differs"))
    end
    pairs=collect(zip(fine.phases,coarse.phases))
    all(a.cycle==b.cycle && a.phase==b.phase && same(a.start_s,b.start_s) &&
        same(a.end_s,b.end_s) for (a,b) in pairs) || throw(ArgumentError("phase grids differ"))
    read_J(r,k)=Rational{BigInt}(k=="gross_generation" ? r.gross_J : r.loads_J[k])
    exact_J=Dict(k=>sum(read_J(r,k) for r in fine.phases) for k in ports)
    measured=Dict(k=>Plant.electric_endpoint(v,RoundNearest) for (k,v) in exact_J)
    grid=Dict(k=>Plant.electric_endpoint(sum(abs(read_J(a,k)-read_J(b,k)) for (a,b) in pairs),
        RoundUp) for k in ports)
    (;dt,ports,pairs,measured,grid,exact_J)
end

# Keep arithmetic on analytic traces available independently of qualification.
function reactor_integrated_gain_bound(fine,coarse,model_W,physical_W,required;shared_terms=())
    reactor_require_gain_pair(fine,coarse)
    reactor_paired_meter_envelope(fine,coarse,model_W,physical_W,required;shared_terms)
end

function reactor_require_gain_pair(fine,coarse)
    regime=fine.cycle ? "closed_cycle" : "steady"
    fine.cycle==coarse.cycle && get(fine,:operating_regime,nothing)==regime ||
        throw(ArgumentError("no closed same-window operating regime"))
    if fine.cycle
        get(coarse,:operating_regime,nothing)==regime &&
            all(x->get(x,:periodic,nothing)!==nothing,(fine,coarse)) ||
            throw(ArgumentError("cycle without installed handoff history"))
        return nothing
    end
    if !hasproperty(coarse,:unpaired)
        get(coarse,:operating_regime,nothing)==regime ||
            throw(ArgumentError("unqualified steady reference"))
        return nothing
    end
    # The first solve has no prior grid. Compare both actual port series
    # now, retaining every other startup, thermal, reserve and field gate.
    for x in (fine,coarse)
        p=get(x,:fuel_observation,nothing)
        p!==nothing && p.subject==x.subject && p.geometry==x.geometry &&
            first(p.clock)==x.start_s && last(reactor_fuel_grid(p))==Rational{BigInt}(x.end_s) ||
            throw(ArgumentError("unbound fuel reference"))
    end
    d=reactor_fuel_discrepancy(fine.fuel_observation,coarse.fuel_observation)
    get(fine,:fuel_discrepancy,nothing)==d ||
        throw(ArgumentError("different fine-grid fuel discrepancy"))
    reactor_recheck_coarse_fuel(coarse.unpaired,d)
end

function reactor_recheck_coarse_fuel(base,d)
    fuel=base.fuel
    fuel["verified"]===true || throw(ArgumentError("unqualified coarse fuel history"))
    c=Dict{String,Any}("port_absolute_errors_atoms_s"=>base.physical)
    k="neutral_storage_absolute_error_atoms_s"
    if length(d.order)==6
        c[k]=base.neutral
    end
    effective=reactor_fuel_envelope(c,d)
    T=Rational{BigInt}
    # Measured overlap is affine in these adverse absolute rate budgets
    # on both sides of the cut. Charge only the additional uncertainty.
    extra=dot([2,2,2,1,1],T.(effective["port_absolute_errors_atoms_s"]).-T.(base.physical))
    length(d.order)==6 && (extra+=2(T(effective[k])-T(base.neutral)))
    bound=T(fuel["propagated_error_kg"])+extra*T(fuel["duration_upper_s"])*T(Plant.TRITIUM_ATOM_KG)
    bound<=min(T(fuel["inventory_error_limit_kg"]),T(fuel["reserve_margin_lower_kg"])) ||
        throw(ArgumentError("paired coarse fuel budget or continuous reserve exceeded"))
    (;propagated_error_kg=Plant.electric_endpoint(bound,RoundUp),effective,
        scope="coarse measured overlap plus the same paired maximum port discrepancies")
end

function reactor_meter_corners(exact_J,required,dt,grid,scale_band,model_W,physical_W,balance)
    exact=Rational{BigInt}
    ports=keys(exact_J)
    enclose(lo,hi)=(Plant.electric_endpoint(lo,RoundDown),Plant.electric_endpoint(hi,RoundUp))
    # All buses require model evidence. Extra upstream terms apply only
    # to their actual receivers and are added without independence credit.
    bands=Dict(k=>exact(grid[k])+exact(scale_band[k])+dt*exact(model_W[k]) for k in ports)
    for (k,v) in physical_W
        bands[k]+=dt*exact(v)
    end
    bands["gross_generation"]+=exact(balance)
    # Keep the represented phase energies through the final subtraction
    # and ratio. Rounded summaries must never feed back into the bound.
    energies=Dict(k=>(max(zero(v),v-bands[k]),v+bands[k]) for (k,v) in exact_J)
    interval=Dict(k=>enclose(v...) for (k,v) in energies)
    watts(k)=energies[k]./dt
    result=Plant.plant_electric_interval([watts("gross_generation")],[watts(k) for k in required])
    all(isfinite,(result.Q_eng_lower,result.Q_eng_upper)) || throw(ArgumentError("nonfinite gain interval"))
    gross=energies["gross_generation"]
    net=enclose(gross[1]-sum(energies[k][2] for k in required),gross[2]-sum(energies[k][1] for k in required))
    (;energies,interval,result,net,gross,bands)
end

# Keep each signed-off measurement tied to the original dimensional
# meter intervals. Summary values alone cannot authenticate a gain.
const REVIEW_POWER_FIELDS=(:start_s,:end_s,:coarse_step_s,:fine_step_s,
    :gross_electric_interval_W,:recirculating_interval_W,:Q_eng_lower,:Q_eng_upper,
    :net_electric_lower_W,:net_electric_upper_W,:net_interval_J,:measured_J,
    :port_intervals_J,:refinement_band_J,:periodic_band_J,:thermal_balance_band_J,
    :model_band_W,:physical_band_W,:meter_phases,:cycle,:preheat_cycles)

function reactor_review_power(bound)
    bound isa Union{NamedTuple,AbstractDict} || return nothing
    out=Dict{String,Any}()
    for k in REVIEW_POWER_FIELDS
        value=bound isa NamedTuple ? get(bound,k,nothing) : get(bound,String(k),nothing)
        value===nothing && return nothing
        out[String(k)]=Receipts.portable_mhd(value)
    end
    out
end

# Preserve the two solved phase books separately from the reduced meter.
# The reference is the immediate parent, never the last available history.
function reactor_meter_source(trace)
    field(x,k)=x isa NamedTuple ? getproperty(x,k) : x[String(k)]
    take(x,ks)=NamedTuple{ks}(Tuple(field(x,k) for k in ks))
    head=take(trace,(:subject,:geometry,:start_s,:end_s,:step_s,:cycle,:preheat_cycles,
        :changes_J,:depletion_J,:mapped_defect,:step_defect))
    phases=[take(r,(:start_s,:end_s,:cycle,:phase,:gross_J,:loads_J,:grid_import_J,
        :grid_export_J,:source_J,:outlet_J,:storage_J,:loss_J)) for r in field(trace,:phases)]
    (;head...,phases)
end

function reactor_meter_sources(fine,coarse)
    # Legacy finite diagnostic traces can lack a startup declaration.
    source(x)=reactor_meter_source(merge((;preheat_cycles=0),x))
    (;fine=source(fine),coarse=source(coarse))
end

function bind_reactor_sources!(bundle,bound,subject,geometry)
    sources=get(bound,:electric_sources,nothing)
    sources===nothing && return
    sources.fine.subject==subject && sources.fine.geometry==geometry ||
        throw(ArgumentError("electric measurement belongs to a different installation"))
    data=Dict{String,Any}(Receipts.portable_mhd(sources))
    data["task_sha256"]=bundle["hifi_review"]["mainline_task_sha256"]
    for key in ("concept_fingerprint","candidate_id")
        data[key]=bundle[key]
    end
    bundle["candidate_electric_sources"]=data
    bundle["hifi_review"]["electric_sources_sha256"]=FusionConceptStage01.discovery_contract_digest(data)
end

function reactor_meter_sources_match(bundle,p)
    data=get(bundle,"candidate_electric_sources",nothing)
    review=bundle["hifi_review"]
    data isa AbstractDict &&
        all(k->get(data,k,nothing) isa AbstractString && !isempty(data[k]) && data[k]==get(bundle,k,nothing),
            ("concept_fingerprint","candidate_id")) &&
        get(data,"task_sha256",nothing)==review["mainline_task_sha256"] &&
        get(review,"electric_sources_sha256",nothing)==FusionConceptStage01.discovery_contract_digest(data) ||
        return false
    fine,coarse=(reactor_meter_source(data[k]) for k in ("fine","coarse"))
    ports=keys(p["model_band_W"])
    raw=p["meter_phases"]
    length(fine.phases)==length(coarse.phases)==length(raw) || return false
    reactor_meter_pair(fine,coarse,setdiff(collect(ports),["gross_generation"]))
    for (x,prefix,step,key) in ((fine,"","fine_step_s","fine_J"),(coarse,"coarse_","coarse_step_s","coarse_J"))
        x.step_s==p[step] && x.cycle===p["cycle"] && x.preheat_cycles===p["preheat_cycles"] &&
            x.start_s==p["start_s"] && x.end_s==p["end_s"] && iszero(x.depletion_J) &&
            all(>=(0),values(x.changes_J)) || return false
        for (r,m) in zip(x.phases,raw)
            r.cycle===m[prefix*"cycle"] && r.phase==m[prefix*"phase"] &&
                r.start_s==m[prefix*"start_s"] && r.end_s==m[prefix*"end_s"] &&
                all(m[key][k]==(k=="gross_generation" ? r.gross_J : r.loads_J[k]) for k in ports) ||
                return false
        end
    end
    T=Rational{BigInt}
    balance=sum(abs(T(r.source_J)-T(r.outlet_J)-T(r.loss_J)-T(r.storage_J))+
        abs(T(r.source_J))*T(fine.mapped_defect) for r in fine.phases)
    Plant.electric_endpoint(balance,RoundUp)==p["thermal_balance_band_J"]
end

function reactor_meter_clock(p,raw,regime,duration,config)
    same(x,y)=FusionConceptStage01.card_number(x) && isapprox(x,y;rtol=1e-12,atol=0)
    periodic=regime=="closed_cycle"
    get(p,"cycle",nothing)===periodic && (periodic || regime=="steady") || return false
    fine=p["fine_step_s"]
    coarse=p["coarse_step_s"]
    requests=reactor_cycle_requests(config)
    warm=get(p,"preheat_cycles",nothing)
    integer(x)=x isa Integer && !(x isa Bool)
    integer(warm) && periodic==!isempty(requests) || return false
    overlap=get(get(config,"l5_verification",Dict()),"steady_overlap",Dict())
    cut=get(overlap,"preheat_end_s",nothing)
    periodic && cut!==nothing && return false
    if periodic
        length(raw)>=12 && iszero(length(raw)%4) && same(coarse,2fine) && warm>0 || return false
        all(==(first(requests)),requests) || return false
        for task in requests
            task isa AbstractDict && get(task,"cycles",nothing)==length(raw)÷4 || return false
            edges=get(task,"phase_edges_s",nothing)
            edges isa AbstractVector && length(edges)==5 && all(FusionConceptStage01.card_number,edges) &&
                iszero(first(edges)) || return false
            AC=FusionConceptStage01.Accounting
            AC.first_observed_cycle(task)==warm+1 || return false
            for (lo,hi,label) in (("start_s","end_s","phase"),("coarse_start_s","coarse_end_s","coarse_phase"))
                all(r->r isa AbstractDict && FusionConceptStage01.card_number(get(r,hi,nothing)),raw) ||
                    return false
                grid=AC.cycle_sample_grid(task,[0.;[r[hi] for r in raw]])
                for (i,r) in enumerate(raw)
                    j=mod1(i,4)
                    offset=fld(i-1,4)*grid.period
                    get(r,label,nothing)==grid.names[j] && same(get(r,lo,nothing),offset+edges[j]) &&
                        same(r[hi],offset+edges[j+1]) || return false
                end
            end
        end
    else
        iszero(warm) && same(get(overlap,"duration_s",duration),duration) || return false
        expected=cut===nothing ? ("window",) : ("preheat","observation")
        length(raw)==length(expected) || return false
        if cut!==nothing
            FusionConceptStage01.card_number(cut) && 0<cut<duration || return false
            for (r,k) in ((first(raw),"end_s"),(last(raw),"start_s"))
                r isa AbstractDict && same(get(r,k,nothing),cut) && same(get(r,"coarse_"*k,nothing),cut) ||
                    return false
            end
        end
        all(r isa AbstractDict && get(r,"phase",nothing)==k for (r,k) in zip(raw,expected)) || return false
    end
    function on_grid(t,h)
        count=t/h
        isfinite(count) && round(count)>=1 && same(round(count)*h,t)
    end
    on_grid(duration,coarse) && on_grid(duration,fine) || return false
    names=String[]
    last_fine=last_coarse=0.
    for (i,r) in enumerate(raw)
        r isa AbstractDict || return false
        name=get(r,"phase",nothing)
        cycle=get(r,"cycle",nothing)
        name isa AbstractString && !isempty(name) && name==get(r,"coarse_phase",nothing) &&
            integer(cycle) && integer(get(r,"coarse_cycle",nothing)) && cycle==r["coarse_cycle"]==(periodic ? cld(i,4) : 1) ||
            return false
        x=get(r,"end_s",nothing)
        y=get(r,"coarse_end_s",nothing)
        same(get(r,"start_s",nothing),last_fine) && same(get(r,"coarse_start_s",nothing),last_coarse) &&
            FusionConceptStage01.card_number(y) && same(x,y) && on_grid(x-last_fine,fine) &&
            on_grid(y-last_coarse,coarse) || return false
        if periodic && i>4
            name==names[mod1(i,4)] && same(x-last_fine,raw[i-4]["end_s"]-raw[i-4]["start_s"]) ||
                return false
        else
            name in names && return false
            push!(names,name)
        end
        last_fine,last_coarse=x,y
    end
    same(last_fine,duration) && same(last_coarse,duration)
end

function reactor_power_replay(p,window,duration,regime,config)
    p isa AbstractDict && window isa AbstractDict || return false
    F=FusionConceptStage01
    valid(x)=F.card_number(x) && x>=0
    same(x,y)=F.card_number(x) && isapprox(x,y;rtol=1e-12,atol=0)
    n=get(window,"steps",nothing)
    n isa Integer && !(n isa Bool) && n>0 &&
        same(get(window,"start_s",nothing),0.) && same(get(window,"end_s",nothing),duration) &&
        all(k->valid(get(p,k,nothing)),("start_s","end_s","fine_step_s","coarse_step_s")) &&
        iszero(p["start_s"]) && same(p["end_s"],duration) &&
        0<p["fine_step_s"]<p["coarse_step_s"] && same(n*p["fine_step_s"],duration) || return false
    raw=get(p,"meter_phases",nothing)
    raw isa AbstractVector && !isempty(raw) && reactor_meter_clock(p,raw,regime,duration,config) || return false
    model=get(p,"model_band_W",nothing)
    model isa AbstractDict && haskey(model,"gross_generation") && length(model)>1 || return false
    ports=keys(model)
    required=setdiff(collect(ports),["gross_generation"])
    for name in ("model_band_W","refinement_band_J","periodic_band_J","physical_band_W","measured_J")
        row=get(p,name,nothing)
        row isa AbstractDict && all(valid,values(row)) &&
            (name=="physical_band_W" ? issubset(keys(row),ports) : keys(row)==ports) || return false
    end
    T=Rational{BigInt}
    exact_J=Dict(k=>zero(T) for k in ports)
    gaps=copy(exact_J)
    t=0.
    for row in raw
        row isa AbstractDict && same(get(row,"start_s",nothing),t) &&
            valid(get(row,"end_s",nothing)) && row["end_s"]>t || return false
        t=row["end_s"]
        for name in ("fine_J","coarse_J")
            q=get(row,name,nothing)
            q isa AbstractDict && keys(q)==ports && all(valid,values(q)) || return false
        end
        for k in ports
            value=T(row["fine_J"][k])
            exact_J[k]+=value
            gaps[k]+=abs(value-T(row["coarse_J"][k]))
        end
    end
    same(t,duration) && valid(get(p,"thermal_balance_band_J",nothing)) || return false
    for k in ports
        Plant.electric_endpoint(exact_J[k],RoundNearest)==p["measured_J"][k] &&
            Plant.electric_endpoint(gaps[k],RoundUp)==p["refinement_band_J"][k] || return false
    end
    dt=T(p["end_s"])
    corners=reactor_meter_corners(exact_J,required,dt,p["refinement_band_J"],p["periodic_band_J"],
        model,p["physical_band_W"],p["thermal_balance_band_J"])
    all(get(p,k,nothing)==v for (k,v) in Receipts.portable_mhd(corners.result)) &&
        get(p,"port_intervals_J",nothing)==Receipts.portable_mhd(corners.interval) &&
        get(p,"net_interval_J",nothing)==collect(corners.net)
end

function reactor_paired_meter_envelope(fine,coarse,model_W,physical_W,required;shared_terms=())
    valid(x)=FusionConceptStage01.card_number(x) && x>=0
    same(a,b)=isapprox(a,b;rtol=1e-12,atol=0)
    (;ports,pairs,measured,grid,exact_J)=reactor_meter_pair(fine,coarse,required)
    exact=Rational{BigInt}
    dt=exact(fine.end_s)-exact(fine.start_s)
    up(x)=Plant.electric_endpoint(x,RoundUp)
    down(x)=Plant.electric_endpoint(x,RoundDown)
    enclose(lo,hi)=(down(lo),up(hi))
    Set(keys(model_W))==ports && all(valid,values(model_W)) &&
        all(k->k in ports,keys(physical_W)) && all(valid,values(physical_W)) ||
        throw(ArgumentError("missing or invalid electric port envelope"))
    shared=shared_electric_bands(fine,shared_terms,ports)
    physical_W=merge((a,b)->up(exact(a)+exact(b)),physical_W,shared.additional_W)
    for x in (fine,coarse)
        iszero(x.depletion_J) && all(>=(0),values(x.changes_J)) ||
            throw(ArgumentError("unreplenished or missing energy inventory"))
    end
    scale_band=Dict(k=>0. for k in ports)
    matched=(;)
    if any(x->get(x,:periodic,nothing)!==nothing,(fine,coarse))
        same(2fine.step_s,coarse.step_s) || throw(ArgumentError("periodic review requires a half step"))
        for x in (fine,coarse)
            q=get(x,:periodic,nothing)
            q!==nothing && q.closed && q.preheat && q.fuel!==nothing && q.lower!==nothing && q.joint!==nothing &&
                Set(keys(q.bands_J))==ports && all(valid,values(q.bands_J)) ||
                throw(ArgumentError("missing closed periodic refinement, startup or uncertainty"))
            for k in ports
                scale_band[k]=up(exact(scale_band[k])+exact(q.bands_J[k]))
            end
        end
        matched=(;periodic_half_step_defect=periodic_pair_defect(fine,coarse))
    end
    balance=up(sum(abs(exact(r.source_J)-exact(r.outlet_J)-exact(r.loss_J)-exact(r.storage_J))+
        abs(exact(r.source_J))*exact(fine.mapped_defect) for r in fine.phases))
    (;energies,interval,result,net,gross,bands)=reactor_meter_corners(exact_J,required,dt,
        grid,scale_band,model_W,physical_W,balance)
    phase_ports(r)=Dict(k=>(k=="gross_generation" ? r.gross_J : r.loads_J[k]) for k in ports)
    preheat_cycles=get(fine,:preheat_cycles,0)
    preheat_cycles===get(coarse,:preheat_cycles,0) ||
        throw(ArgumentError("coarse and fine startup clocks differ"))
    meter_phases=[(;start_s=x.start_s,end_s=x.end_s,cycle=x.cycle,phase=x.phase,
        coarse_start_s=y.start_s,coarse_end_s=y.end_s,coarse_cycle=y.cycle,coarse_phase=y.phase,
        fine_J=phase_ports(x),coarse_J=phase_ports(y)) for (x,y) in pairs]
    function pointwise_exchange_interval(key)
        value=sum(exact(getproperty(r,key)) for r in fine.phases)
        # Rectification is 1-Lipschitz. Resolve grid differences on each
        # rectified meter, even where imports and exports cancel in net.
        width=sum(abs(exact(getproperty(a,key))-exact(getproperty(b,key))) for (a,b) in pairs)+
            dt*(sum(exact,values(model_W))+sum(exact,values(physical_W);init=zero(exact)))+
            exact(balance)+sum(exact,values(scale_band))
        enclose(max(zero(value),value-width),value+width)
    end
    # Signed phase averages do not bound the amount of counterflow.
    # For any nonnegative draw and generation profiles, imports cannot
    # exceed draw and exports cannot exceed generation. The opposite
    # endpoints follow from the net identity. Do not credit cancellation.
    import_bound=enclose(max(zero(exact),-exact(net[2])),sum(energies[k][2] for k in required))
    export_bound=enclose(max(zero(exact),exact(net[1])),gross[2])
    merge(result,(;recirculating_upper_W=last(result.recirculating_interval_W),
        grid_import_interval_J=import_bound,grid_export_interval_J=export_bound,
        exchange_scope="arbitrary within-phase reversal with nonnegative draw and generation",
        conditional_pointwise_J=(;imports=pointwise_exchange_interval(:grid_import_J),
            exports=pointwise_exchange_interval(:grid_export_J),
            requires="absolute time-integrated deviations on every power channel, not phase means"),
        net_interval_J=net,meter_phases,cycle=fine.cycle,preheat_cycles,
        electric_sources=reactor_meter_sources(fine,coarse),
        grid_import_J=sum(r.grid_import_J for r in fine.phases),grid_export_J=sum(r.grid_export_J for r in fine.phases),
        measured_J=measured,port_intervals_J=interval,refinement_band_J=grid,periodic_band_J=scale_band,matched...,thermal_balance_band_J=balance,
        model_band_W=model_W,physical_band_W=physical_W,shared_response=shared,maximum_model_uncertainty=maximum(
            up(bands[k]/max(exact_J[k]+bands[k],exact(floatmin(Float64)))) for k in ports),
        start_s=fine.start_s,end_s=fine.end_s,coarse_step_s=coarse.step_s,fine_step_s=fine.step_s,
        scope="paired phase integrals and declared simultaneous meter envelopes; model calibration not established"))
end

function reactor_trace_gain_bound(trace,reference,audit,data,metered,transports,rates,services,kinetic,pipe_W,recovered;
    beam_allowance=(;electric_W=0.,capture_W=0.))
    trace===nothing && throw(ArgumentError("missing integrated thermal history"))
    get(audit,:operating_regime,nothing)==(trace.cycle ? "closed_cycle" : "steady") ||
        throw(ArgumentError("unqualified electric observation"))
    (reference===nothing || get(reference,:electric_trace,nothing)===nothing) &&
        throw(ArgumentError("missing same-window electric refinement"))
    paired=reactor_require_gain_pair(trace,reference.electric_trace)
    budget=reactor_meter_error_budget(trace,reference,audit,data,metered,transports,rates,
        services,kinetic,pipe_W,recovered;beam_allowance)
    paired===nothing ? budget : merge(budget,(;paired_coarse_fuel=paired))
end

function reactor_meter_error_budget(trace,reference,audit,data,metered,transports,rates,services,kinetic,pipe_W,recovered;
    beam_allowance=(;electric_W=0.,capture_W=0.))
    trace===nothing && throw(ArgumentError("missing integrated thermal history"))
    coarse=reference===nothing ? nothing : get(reference,:electric_trace,nothing)
    coarse===nothing && throw(ArgumentError("missing same-window electric refinement"))
    contract=get(data,"electric_uncertainty",nothing)
    contract isa AbstractDict && get(contract,"basis",nothing) isa AbstractString &&
        !isempty(strip(contract["basis"])) && get(contract,"absolute_W",nothing) isa AbstractDict ||
        throw(ArgumentError("missing simultaneous electric model error envelope"))
    model=contract["absolute_W"]
    all(x->FusionConceptStage01.card_number(x) && x>=0,values(model)) &&
        get(model,"gross_generation",0.)>0 || throw(ArgumentError("unresolved conversion uncertainty"))
    e=audit.operation_evidence
    if trace.cycle
        meters=get(e,"phase_meters",Dict())
        get(meters,"status",nothing)=="reconciled" && isempty(get(meters,"unmetered",["missing"])) &&
            length(get(meters,"cycles",()))>=2 && all(r->iszero(r["minimum_recharge_J"]),meters["cycles"]) ||
            throw(ArgumentError("missing phase meters or unreplenished cycle"))
    end
    for x in (trace,coarse)
        if x.cycle
            debits=get(x,:period_debits,())
            length(debits)>=2 && 4length(debits)==length(x.phases) && all(iszero,debits) ||
                throw(ArgumentError("refinement lacks a replenished four-phase inventory"))
        end
        stores=keys(x.changes_J)
        "cold_availability" in stores && all(prefix->any(k->startswith(k,prefix),stores),
            ("rotor/","return/","secondary/")) || throw(ArgumentError("missing service inventory"))
    end
    kinetic===nothing && throw(ArgumentError("missing transport envelope"))
    eV=FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    length(rates)==length(transports)>0 || throw(ArgumentError("missing thermal source response"))
    nuclear=sum(rate*eV*(3sum(r.standard_error[3:4])+r.evaluation_kerma_bound_eV+r.aggregate_MT5_Q_bound_eV)
        for (r,rate) in zip(transports,rates))
    footprint=sum(abs(v) for (k,v) in recovered if k!="target_heat";init=0.)
    cold=(services.ambient_temperature_K/services.cold_temperature_K-1)/services.cryogenic_second_law_efficiency
    electric=kinetic.conductive_W/services.wall_plug_efficiency+
        kinetic.particle_enthalpy_W/min(services.wall_plug_efficiency,services.fuel_feed_heater_efficiency)
    physical=Dict("gross_generation"=>beam_allowance.capture_W+nuclear+footprint+kinetic.conductive_W+kinetic.particle_enthalpy_W,
        "auxiliary_wall_plug"=>electric+beam_allowance.electric_W,"coolant_pumping"=>pipe_W/services.pump_efficiency,
        "cryogenic_refrigeration"=>cold*nuclear)
    independent=reactor_electric_holdout(trace,contract,model)
    if hasproperty(beam_allowance,:support_J)
        duration=trace.end_s-trace.start_s
        for x in (trace,coarse)
            b=beam_holdout_residual(x,contract["holdout"]["phases"])
            b.supply_J<=beam_allowance.efficiency_W*duration &&
                b.return_J<=beam_allowance.return_W*duration &&
                b.capture_J<=beam_allowance.capture_W*duration ||
                throw(ArgumentError("beam incident supply, capture or current exceeds the same-window envelope"))
            x===trace && (independent=merge(independent,(;beam=b)))
        end
    end
    # Track work errors before generator efficiency, with no cancellation
    # across windows or reliance on a compensating change in motor draw.
    shaft_J=sum((sum((v for (key,v) in get(s,"shaft_meters_J",Dict()) if
        startswith(key,"turbomachinery/"));init=0.) for s in independent.service_residuals);init=0.)
    shaft_W=shaft_J/(trace.end_s-trace.start_s)
    physical["gross_generation"]+=shaft_W
    shared_terms=get(contract,"shared_responses",())
    if !isempty(shared_terms)
        FusionConceptStage01.discovery_contract_digest(Dict("subject"=>trace.subject,"geometry"=>trace.geometry,
            "responses"=>shared_terms))==get(contract,"shared_responses_sha256",nothing) ||
            throw(ArgumentError("unbound response support"))
    end
    result=reactor_paired_meter_envelope(trace,coarse,model,physical,keys(metered.loads);shared_terms)
    # Keep the same resolution floor as system_engineering_gain, at
    # the adverse corners rather than only the nominal draw.
    duration=trace.end_s-trace.start_s
    dmin,dmax=result.recirculating_interval_W
    scale=max(dmax,last(result.gross_electric_interval_W))*duration
    dmin*duration>max(abs(audit.balance.defect),64eps(Float64)*scale) ||
        throw(ArgumentError("recirculating interval below ledger resolution"))
    merge(result,(;model_basis=contract["basis"],independent,shaft_holdout_band_W=shaft_W,nuclear_heat_band_W=nuclear,
        shared_beam_source=get(beam_allowance,:source,nothing),
        joint_scope="discrete_support_only unless all submodels provide continuous enclosures",
        unresolved_footprint_band_W=footprint,kinetic_electric_band_W=electric,
        external_pipe_electric_band_W=physical["coolant_pumping"],
        maximum_model_uncertainty=max(result.maximum_model_uncertainty,kinetic.relative_allowance)))
end

function reactor_electric_subject(config)
    # The installation digest includes the holdout itself. Remove only
    # this derived field from the meter key, never from check_axial_support.
    inputs=deepcopy(FusionConceptStage01.hifi_physical_config(config))
    data=inputs["l5_verification"]
    delete!(data,"electric_uncertainty")
    haskey(data,"design_basis") && delete!(data["design_basis"],"installation_sha256")
    haskey(inputs,"l5_controls") && delete!(inputs["l5_controls"],"electric_uncertainty")
    FusionConceptStage01.discovery_contract_digest(inputs)
end

# Bind an independent meter series to this operating point. This checks
# finite support only. Provenance and physical calibration are separately
# reviewed, and no interpolation to other inputs is implied.
function service_holdout_residual(s,row,limits)
    fields=["secondary_mass_kg","inputs_J","outputs_J","initial_state","final_state"]
    haskey(s,"shaft_meters_J") && push!(fields,"shaft_meters_J")
    reference=get(row,"service_measurements",nothing)
    errors=get(row,"service_absolute_error",nothing)
    all(x->x isa AbstractDict && Set(keys(x))==Set(fields),(limits,reference,errors)) ||
        throw(ArgumentError("incomplete independent service history"))
    positive(x)=FusionConceptStage01.card_number(x) && x>=0
    map(fields) do field
        actual=get(s,field,nothing)
        ref=reference[field]
        err=errors[field]
        bound=limits[field]
        all(x->x isa AbstractDict && !isempty(x),(actual,ref,err,bound)) &&
            keys(actual)==keys(ref)==keys(err)==keys(bound) ||
            throw(ArgumentError("unmatched service channels for $field"))
        deviations=Dict{String,Float64}()
        for k in keys(actual)
            all(FusionConceptStage01.card_number,(actual[k],ref[k])) &&
                positive(err[k]) && positive(bound[k]) ||
                throw(ArgumentError("invalid service observation for $field/$k"))
            d=abs(actual[k]-ref[k])+err[k]
            d<=bound[k] || throw(ArgumentError("service envelope exceeded for $field/$k"))
            deviations[k]=d
        end
        field=>deviations
    end |> Dict
end

# Cooling perturbation bench. Compare the measured shaft increments,
# retaining the signed net and the sum of absolute deviations. Without
# the original synchronized rotor and bus histories there is no
# integration in time and no permission to transfer this to a plant.
function reactor_electric_holdout(measurement::AbstractDict,prediction::AbstractDict)
    all(k->haskey(measurement,k) && get(prediction,k,nothing)==measurement[k],
        ("subject","forcing","duration_s")) && measurement["duration_s"]>0 &&
        !isempty(strip(measurement["source"])) && !isempty(strip(prediction["implementation"])) ||
        throw(ArgumentError("unmatched shaft test or clock"))
    difference(k)=begin
        x,y=prediction[k],measurement[k]
        all(FusionConceptStage01.card_number,(x,y)) || throw(ArgumentError("invalid shaft response"))
        x-y
    end
    turbine=difference("turbine_delta_W")
    compressor=difference("compressor_delta_W")
    (;turbine,compressor,shaft_error_W=turbine-compressor,absolute_budget_W=abs(turbine)+abs(compressor),
        pressure_error_Pa=difference("compressor_rise_delta_Pa"),scope="bench increments only",
        implementation=prediction["implementation"],dynamic_plant_validated=false)
end

# Cross-code EOS check. These residuals never stand in for a dynamic
# generator, cold-end or grid-exchange holdout.
function reactor_electric_holdout(data::AbstractDict)
    data["eos"]=="Span-Wagner" && !isempty(strip(data["implementation"])) &&
        !isempty(data["rows"]) || throw(ArgumentError("missing CO2 comparison"))
    errors=map(data["rows"]) do row
        s=Plant.co2_state(row["T"],row["p"])
        values=(s.density_kg_m3,s.enthalpy_J_kg,s.cp_J_kg_K,s.speed_of_sound_m_s)
        refs=map(k->row[k],("rho","h","cp","sound"))
        all(x->isfinite(x)&&x>0,refs) || throw(ArgumentError("invalid external EOS references"))
        collect(abs.(values./refs.-1))
    end
    (;relative_errors=errors,worst=maximum(maximum,errors),implementation=data["implementation"],
        scope="shared EOS, discrete_support_only",dynamic_holdout=false)
end

# Independent observations share the electric holdout identity, geometry,
# phase clock and calibration lineage. The comparison is in joules.
function beam_holdout_residual(trace,rows)
    phases=get(trace,:beam,nothing)
    phases!==nothing && length(phases)==length(rows)>0 || throw(ArgumentError("missing beam phases"))
    residual=Dict(k=>0. for k in keys(first(phases)))
    previous=nothing
    for (p,row) in zip(phases,rows)
        x=get(row,"beam_J",nothing)
        e=get(row,"beam_absolute_error_J",nothing)
        x isa AbstractDict && e isa AbstractDict && keys(x)==keys(e) &&
            Set(keys(x))==Set(String.(keys(p))) || throw(ArgumentError("incomplete independent beam measurements"))
        for k in keys(p)
            v=x[String(k)]
            err=e[String(k)]
            FusionConceptStage01.card_number(v) && (k==:returned || v>=0) &&
                FusionConceptStage01.card_number(err) && err>=0 || throw(ArgumentError("invalid independent beam meter"))
            residual[k]+=abs(v-getproperty(p,k))+err
        end
        previous===nothing || abs(x["initial"]-previous.final)<=e["initial"]+previous.error ||
            throw(ArgumentError("holdout in-flight stock is discontinuous"))
        previous=(;final=x["final"],error=e["final"])
        channels=("incident","initial","captured","transmitted","final")
        abs(x["incident"]+x["initial"]-x["captured"]-x["transmitted"]-x["final"])<=
            sum(e[k] for k in channels)+64eps(max(x["incident"]+x["initial"],floatmin(Float64))) ||
            throw(ArgumentError("independent beam energy does not balance"))
        x["supply"]+e["supply"]>=x["incident"]-e["incident"] ||
            throw(ArgumentError("beam input exceeds electrical supply"))
        x["supply"]-e["supply"]<=row["energy_J"]["auxiliary_wall_plug"]+row["absolute_error_J"]["auxiliary_wall_plug"] ||
            throw(ArgumentError("beam supply absent from auxiliary meter"))
    end
    (;supply_J=residual[:supply],return_J=residual[:returned],capture_J=residual[:captured],residual)
end

function reactor_electric_holdout(trace,contract,model)
    data=get(contract,"holdout",nothing)
    data isa AbstractDict && get(data,"subject",nothing)==trace.subject &&
        get(data,"geometry",nothing)==trace.geometry &&
        get(data,"regime",nothing)==(trace.cycle ? "closed_cycle" : "steady") &&
        get(data,"scope",nothing)=="measured_window" ||
        throw(ArgumentError("missing independent same-subject electric holdout"))
    origin=get(data,"source",nothing)
    base=get(data,"base_table",nothing)
    lineage=FusionConceptStage01.validation_lineage(contract,base,origin)
    get(data,"base_sha256",nothing)==lineage.table_sha256[base] ||
        throw(ArgumentError("electric holdout source digest differs"))
    rows=get(data,"phases",nothing)
    rows isa AbstractVector && length(rows)==length(trace.phases) &&
        FusionConceptStage01.discovery_contract_digest(data)==get(contract,"holdout_sha256",nothing) ||
        throw(ArgumentError("missing or stale electric holdout records"))
    valid(x)=FusionConceptStage01.card_number(x) && x>=0
    residual=Dict(k=>0. for k in keys(model))
    exchange=Dict("grid_import_J"=>0.,"grid_export_J"=>0.)
    service_residuals=Any[]
    for (r,row) in zip(trace.phases,rows)
        row isa AbstractDict && all(get(row,String(k),nothing)==getproperty(r,k) for k in
            (:cycle,:phase,:start_s,:end_s)) || throw(ArgumentError("electric holdout phase differs"))
        s=get(r,:services,nothing)
        if s!==nothing
            source=get(s,"service_model",Dict())
            for key in ("calibration_source","holdout_source")
                get(source,key,nothing) in union(lineage.calibration_tables,lineage.selection_tables) ||
                    throw(ArgumentError("untraced service model source $key"))
            end
            push!(service_residuals,service_holdout_residual(s,row,get(contract,"service_limits",nothing)))
        elseif haskey(row,"service_measurements") || haskey(contract,"service_limits")
            throw(ArgumentError("no corresponding measured service phase"))
        end
        meters=get(row,"energy_J",nothing)
        error=get(row,"absolute_error_J",nothing)
        meters isa AbstractDict && error isa AbstractDict && keys(meters)==keys(error)==keys(model) &&
            all(valid,values(meters)) && all(valid,values(error)) ||
            throw(ArgumentError("incomplete independent meter uncertainty"))
        # Net agreement alone cannot distinguish opposite intraphase
        # flows. Require both rectified meters on the independent clock.
        for k in keys(exchange)
            v=get(row,k,nothing)
            allowance=get(row,k*"_error",nothing)
            valid(v) && valid(allowance) || throw(ArgumentError("missing independent grid meter at $k"))
            deviation=abs(getproperty(r,Symbol(k))-v)+allowance
            deviation<=sum(values(model))*(r.end_s-r.start_s) ||
                throw(ArgumentError("grid exchange envelope exceeded at $k"))
            exchange[k]+=deviation
        end
        observed=meters["gross_generation"]-sum(v for (k,v) in meters if k!="gross_generation")
        abs(row["grid_export_J"]-row["grid_import_J"]-observed)<=sum(values(error))+
            row["grid_export_J_error"]+row["grid_import_J_error"] ||
            throw(ArgumentError("independent grid and service meters disagree"))
        for k in keys(model)
            measured=k=="gross_generation" ? r.gross_J : r.loads_J[k]
            deviation=abs(measured-meters[k])+error[k]
            deviation<=model[k]*(r.end_s-r.start_s) ||
                throw(ArgumentError("electric model envelope exceeded at $k"))
            residual[k]+=deviation
        end
    end
    isempty(service_residuals) || length(service_residuals)==length(rows) ||
        throw(ArgumentError("partial service history"))
    eos=haskey(contract,"co2_eos_crosscheck") ? reactor_electric_holdout(contract["co2_eos_crosscheck"]) : nothing
    (;origin,base,lineage...,service_residuals,eos,experimental_calibration_status="unverified",
        holdout_sha256=contract["holdout_sha256"],
        absolute_deviation_J=residual,grid_deviation_J=exchange,scope="measured window only",continuous_coverage="not_established")
end
