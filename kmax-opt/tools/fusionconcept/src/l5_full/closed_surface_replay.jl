function closed_section_errors_match(section,samples=section)
    x=samples["endpoints_m"];b=samples["strength_T"];g=samples["contravariant_metric"]
    length(x)==length(b)==length(g)==2 && all(v->length(v)==3 && all(isfinite,v),[x;g]) &&
        all(v->v>0 && isfinite(v),b) && all(v->v[1]>0 && v[1]*v[3]>v[2]^2,g) &&
        isapprox(GK.seam_distance(x[1],x[2],get(section,"seam_rotation_rad",0.)),section["position_error_m"];rtol=1e-12) &&
        isapprox(abs(b[1]-b[2])/b[1],section["field_relative_error"];rtol=1e-12) &&
        if haskey(section,"twist")
            seam=GK.metric_seam(g[1],g[2])
            all(k->isapprox(section[string(k)],seam[k];rtol=1e-12),keys(seam))
        else
            isapprox(norm(g[1]-g[2])/norm(g[1]),section["metric_relative_error"];rtol=1e-12)
        end
end

# Reconstruct each pitch equation from the three measured distributions.
# A section flux is signed along B. Its finite-volume face currents are
# normalized to the centre area, never added to the physical normal moment.
function parallel_section_replayed(p,charges,resolution;historical_midpoint=false,historical_v4=false,
        comparison=false)
    a=p["parallel_continuity"]
    historical=historical_midpoint || historical_v4
    comparison && historical && return false
    electric=get(a,"parallel_section_field_V_m",0.)
    electrostatic=haskey(a,"parallel_potential_V")
    ledger=get(a,"parallel_momentum",nothing)
    if historical
        haskey(a,"parallel_momentum") && return false
    else
        ledger isa AbstractDict && ledger["collision_model"]==(comparison ? "kim_linearized" : "lorentz") &&
            ledger["background_feedback"]=="not_evolved" &&
            ledger["source_first_moment"]==(electrostatic ? "periodic_electrostatic_force" : "even_drive_and_scalar_projection") &&
            length(ledger["by_species"])==length(charges) || return false
    end
    N=a["pitch_cells"];K=a["energy_cells"]
    N==resolution["bootstrap_pitch_cells"]>=8 && K==resolution["bootstrap_energy_cells"]>=8 &&
        a["coulomb_speed_scaling"]===true && length(a["cells"])==length(charges)*K &&
        length(a["inputs"])==length(charges)==length(p["parallel_particles"])==length(p["parallel_energy_J"]) || return false
    B=a["strength_T"];ds=a["spacing_m"]
    length(B)==3 && all(x->isfinite(x)&&x>0,(B...,ds,a["metric"])) || return false
    if electrostatic
        potential=a["parallel_potential_V"];j=cld(length(potential)+1,2)
        length(potential)>=4 && iseven(length(potential)) && all(isfinite,potential) &&
            abs(electric-(potential[j-1]-potential[j+1])/(2ds))<=
                8eps(Float64)*max(abs(electric),abs(potential[j-1]/ds),abs(potential[j+1]/ds)) || return false
    end
    L=(1+B[2]/B[1])/2;R=(1+B[2]/B[3])/2
    dx=2/N
    if historical_midpoint
        haskey(a,"quadrature") && return false
        energies=range(16/K;step=32/K,length=K)
        weights=sqrt.(energies).*exp.(-energies)
        weights./=sum(weights)
    else
        haskey(a,"quadrature") || return false
        measured=a["quadrature"]
        rule=GK.maxwell_energy_quadrature(K)
        measured["rule"]==rule.rule && measured["energy_cells"]==K &&
            length(measured["energy_ratio"])==length(measured["probability"])==K || return false
        energies=rule.energy_ratio
        weights=rule.probability
        for (observed,expected) in ((measured["energy_ratio"],energies),(measured["probability"],weights))
            all(x->FusionConceptStage01.card_number(x)&&x>0,observed) &&
                all(isapprox.(observed,expected;rtol=1e-12,atol=0.)) || return false
        end
    end
    close(x,y,scale=abs(y))=isfinite(x) && isfinite(y) && isfinite(scale) &&
        abs(x-y)<=1e-10*max(abs(y),scale,floatmin(Float64))
    terms=("left_Pa","right_Pa","divergence_N_m3","mirror_N_m3","lorentz_N_m3",
        "restoring_N_m3","background_transfer_N_m3")
    for (i,Z) in pairs(charges)
        s=a["inputs"][i]
        T=s["temperature_J"];m=s["mass_kg"];n=s["density_m3"]
        q=Z*GK.GK_ELEMENTARY_CHARGE
        s["charge_number"]==Z!=0 && all(x->isfinite(x)&&x>0,(T,m,n,s["thermal_scattering_s_inv"])) &&
            length(p["parallel_particles"][i])==length(p["parallel_energy_J"][i])==K || return false
        for (k,u) in pairs(energies)
            row=a["cells"][(i-1)*K+k]
            row["species"]==i && row["bin"]==k || return false
            l,h,r=row["left"],row["center"],row["right"]
            length(l)==length(h)==length(r)==N || return false
            E=T*u;w=weights[k]*n
            close(p["parallel_energy_J"][i][k],E) || return false
            v=sqrt(2E/m);nu=s["thermal_scattering_s_inv"]/u^1.5
            force=s["density_gradient_m_inv"]+(u-1.5)*s["temperature_gradient_m_inv"]-q*a["electric_field_V_m"]/T
            mu=row["multiplier_s_inv"]
            left=right=center=drive=scale=stream_scale=0.
            if historical
                (haskey(row,"momentum") || haskey(row,"flow")) && return false
            else
                haskey(row,"momentum") && haskey(row,"flow") || return false
            end
            flow=get(row,"flow",0.)
            FusionConceptStage01.card_number(flow) && (comparison || iszero(flow)) || return false
            prev=prev_mirror=prev_diffusion=0.
            stress_l=stress_r=mirror_sum=diffusion_sum=restore_sum=rhs=0.
            pitch_flow=pitch_square=pitch_scale=electric_moment=0.
            for j in 1:N
                x=-1+(j-.5)*dx
                fl=L*v*x*(x>0 ? l[j] : h[j])
                fr=R*v*x*(x>0 ? h[j] : r[j])
                left+=fl;right+=fr;center+=v*x*h[j]
                stream_scale+=abs(fl)+abs(fr)+abs(v*x*h[j])
                field_drive=q*electric*v*x/T
                d=(x^2*a["curvature_m_inv"]+(1-x^2)*a["gradB_m_inv"]/2)*sqrt(a["metric"])/B[2]*(2E/q)*force+field_drive
                electric_moment+=x*field_drive
                drive+=d
                width=(1-(-1+j*dx)^2)/2
                mirror=width*v*(R-L)/(ds*dx)
                scatter=nu*width/dx^2
                mirror_face=j==N ? 0. : mirror*(h[j]+h[j+1])/2
                diffusion_face=j==N ? 0. : scatter*(h[j]-h[j+1])
                next=mirror_face+diffusion_face
                correction=-nu*x*flow
                # Direct first moment of the original pitch-face differences.
                # This does not use the Lorentz eigenvalue identity in the solver.
                stress_l+=x*fl;stress_r+=x*fr
                mirror_sum+=x*(mirror_face-prev_mirror)
                diffusion_sum+=x*(diffusion_face-prev_diffusion)
                restore_sum+=x*correction
                rhs+=x*(d-mu)
                pitch_flow+=x*h[j];pitch_square+=x*x;pitch_scale+=abs(x*h[j])
                prev_mirror=mirror_face;prev_diffusion=diffusion_face
                # Use uncancelled face terms for roundoff, including a
                # large collision frequency acting on a nearly flat pitch law.
                scale+=(abs(fl)+abs(fr))/ds+abs(d)+abs(mu)+abs(prev)+abs(next)+
                    (j==N ? 0. : (abs(mirror)+scatter)*(abs(h[j])+abs(h[j+1])))
                close((fr-fl)/ds+next-prev+mu+correction,d,scale) || return false
                prev=next
            end
            close((right-left)/ds,drive-N*mu,scale) || return false
            if !historical
                comparison && !close(pitch_square*flow,pitch_flow,pitch_scale) && return false
                close(rhs,electric_moment,scale) || return false
                divergence=(stress_r-stress_l)/ds
                exchange=diffusion_sum+restore_sum
                close(divergence+mirror_sum+exchange,rhs,scale) || return false
                comparison && !close(exchange,0.,nu*pitch_scale) && return false
                unit=m*v*w/N
                values=(stress_l,stress_r,divergence,mirror_sum,diffusion_sum,restore_sum,exchange)
                measured=row["momentum"]
                for (j,key) in pairs(terms)
                    scale_term=j<=2 ? stream_scale : j<=4 ? scale : nu*pitch_scale
                    close(measured[key],unit*values[j],unit*scale_term) || return false
                end
            end
            for (key,value) in (("left_flux",left),("right_flux",right),("center_flux",center))
                f=row[key];x=w*value/N
                close(f["particles_m2_s"],x,w*stream_scale/N) &&
                    close(f["energy_W_m2"],E*f["particles_m2_s"]) &&
                    close(f["current_A_m2"],q*f["particles_m2_s"]) || return false
            end
            row["center_flux"]["particles_m2_s"]==p["parallel_particles"][i][k] || return false
            for (key,value,bound) in (("drive",drive,abs(drive)),("compensation",-N*mu,N*abs(mu)),
                    ("divergence",(right-left)/ds,stream_scale/ds))
                f=row[key]
                close(f["particles_m3_s"],w*value/N,w*bound/N) &&
                    close(f["energy_W_m3"],E*f["particles_m3_s"]) &&
                    close(f["charge_C_m3_s"],q*f["particles_m3_s"]) || return false
            end
        end
        if !historical
            for key in terms
                amounts=[a["cells"][(i-1)*K+k]["momentum"][key] for k in 1:K]
                close(ledger["by_species"][i][key],sum(amounts),sum(abs,amounts)) || return false
            end
        end
    end
    if !historical
        for key in terms
            amounts=[s[key] for s in ledger["by_species"]]
            close(ledger["total"][key],sum(amounts),sum(abs,amounts)) || return false
        end
    end
    true
end


# Boundary-only audit for a measured normal spectrum. This never certifies
# transport stationarity, the magnetic return or pressure feedback.
function closed_surface_return_replayed(measurement)
    try
        t=measurement["radial_boundary_transfer"]
        f=t["face"]
        surface=f["surface_quadrature"]
        panels=surface["panels"]
        area=f["radial_area_m2"]
        surface["geometry_sha256"]==measurement["geometry_sha256"] &&
            length(panels)==prod(surface["angular_cells"]) &&
            isapprox(sum(p["area_m2"] for p in panels),area;rtol=1e-12) || return false
        for w in ("early","late"),d in ("outward","inward"),k in ("particles","energy","second_energy_moment")
            measured=hcat(f["directional_spectrum"][w][d][k]...)
            integrated=sum(p["area_m2"].*hcat(p["spectrum"][w][d][k]...) for p in panels)
            isapprox(integrated,area.*measured;rtol=1e-12,atol=0.) || return false
        end
        supply=f["edge_return_supply"]
        supply["qualified"] && isempty(supply["violations"]) && isempty(supply["grid_gaps"]) || return false
        # Includes the independently reconstructed Maxwellian, per-bin
        # inventory, specular reflection, second moments and energy bound.
        t["species"]==["D","T","electron"] && t["model"]=="closed_dt_e_energy_bins" || return false
        edges=Edge.burn_energy_nodes_keV(measurement["resolution"]["burn_energy_cells"]).*Edge.keV_J
        edges==f["spectrum_edges_J"] || return false
        order=[only(findall(p->p["charge_number"]==Edge.charge_numbers[k] &&
            isapprox(p["mass_kg"],Edge.masses[k];rtol=1e-5),f["species"])) for k in (1,2,4)]
        for (w,prefix) in enumerate(("early","late"))
            counts=hcat(f[prefix*"_particle_flux_by_species"]...)
            work=hcat(f[prefix*"_energy_flux_by_species"]...)
            size(counts)==size(work)==(length(edges),3) || return false
            replay_directional_exchange(measurement,t,f,edges,area,order,w,prefix,counts,work,t["model"])
        end
        n=t["particles_s"]
        abs(n[1]+n[2]-n[3])<=1e-12*max(maximum(abs,n),floatmin(Float64))
    catch err
        err isa Union{ArgumentError,KeyError,BoundsError,MethodError,TypeError,DomainError,DimensionMismatch} || rethrow()
        false
    end
end

# Keep a single backing buffer across panels. Independent slabs store
# the number, energy and second energy moment for each flow direction.
# Views never escape replay. Each panel must rebuild all six fields.
function panel_spectrum_views(buffer,base)
    (;particle_m2_s=view(buffer,:,:,:,base),energy_W_m2=view(buffer,:,:,:,base+1),
        second_energy_moment_J2_m2_s=view(buffer,:,:,:,base+2))
end

function replay_panel_moments!(data,axial,w,scale)
    for (key,field) in (("particles",axial.particle_m2_s),("energy",axial.energy_W_m2),
            ("second_energy_moment",axial.second_energy_moment_J2_m2_s))
        columns=hcat(data[key]...)
        values=view(field,:,:,w)
        size(columns)==size(values) || return false
        if scale===nothing
            isapprox(columns,values;rtol=1e-12,atol=0.) || return false
        else
            all(x->isfinite(x)&&x>=0,columns) || return false
            values .+= scale.*columns
        end
    end
    true
end

Base.@noinline function replay_normal_panel!(buffer,p,face,areas,angle,charges,measurement,coupled,paired)
    ids=p["face_ids"]
    seam=p["seam"];section=p["section_return"]
    if haskey(section,"field_periods")
        n=section["field_periods"];k=section["section_index"]
        n isa Integer && n>0 && k isa Integer && k>0 && cld(k,n)==section["turns"] &&
            0<=section["field_symmetry_error"]<=sqrt(eps(Float64)) &&
            section["seam_rotation_rad"]==seam["seam_rotation_rad"]==section["toroidal_direction"]*2π*mod(k,n)/n || return false
    end
    p["representative_face"] in ids && p["periodic_seam_passed"] &&
        section["toroidal_direction"] in (-1,1) && closed_section_errors_match(section) &&
        seam["passed"]===true && closed_section_errors_match(seam,section["fine_samples"]) &&
        isapprox(2seam["spacing_m"],section["spacing_m"];rtol=1e-10) &&
        section["turns"] isa Integer && section["turns"]>0 && isfinite(section["half_arc_m"]) && section["half_arc_m"]>0 &&
        0<=section["section_phase_error_rad"]<1e-7 && section["fine_trace_inside_wall"] && section["independent_fine_seam"]==seam &&
        all(x->isfinite(x["spacing_m"]) && x["spacing_m"]>0 && 0<=x["position_error_m"]<=x["spacing_m"] &&
            0<=x["field_relative_error"]<=.02 && 0<=x["metric_relative_error"]<=.02,(seam,section)) &&
        p["transport_qualified"] && 0<=p["independent_balance"]<1e-6 && iszero(p["numerical_floor_J"]) &&
        isapprox(sum(areas[ids]),p["area_m2"];rtol=1e-12) &&
        isapprox(p["parallel_section_m"],p["position_m"];rtol=1e-12) || return false
    projection=p["normal_field_cosine"]
    abs(projection)<=1+64eps() && isapprox(projection,angle[p["representative_face"]];atol=64eps()) || return false
    factors=closed_panel_projection(ids,areas,angle)
    all(k->isapprox(p["panel_projection"][string(k)],factors[k];atol=64eps(),rtol=1e-12),keys(factors)) || return false
    edges=face["spectrum_edges_J"]
    fill!(buffer,0.)
    parallel_out=panel_spectrum_views(buffer,1)
    parallel_in=panel_spectrum_views(buffer,4)
    net=factors.parallel_positive+factors.parallel_negative
    parallel_windows=coupled ? p["parallel_windows"] : (p,p)
    length(parallel_windows)==2 || return false
    carry=zeros(length(charges))
    for (w,row) in enumerate(parallel_windows)
        energy=hcat(row["parallel_energy_J"]...)
        particles=hcat(row["parallel_particles"]...)
        if coupled
            parallel_section_replayed(row,charges,measurement["resolution"]) || return false
            a=row["parallel_continuity"]
            species=[GK.NeoclassicalSpecies(x["mass_kg"],x["charge_number"],x["density_m3"],x["temperature_J"],
                x["density_gradient_m_inv"],x["temperature_gradient_m_inv"],x["thermal_scattering_s_inv"]) for x in a["inputs"]]
            quad=a["quadrature"];reported=row["momentum"]
            starts=face["starts_s"];stops=face["stops_s"]
            start=w==1 ? first(starts) : 0.
            isapprox(reported["duration_s"],stops[w]-starts[w];rtol=1e-10) && reported["start_s"]==start &&
                all(isapprox.(reported["background_m_s"],carry;rtol=1e-10,atol=0.)) || return false
            replay=GK.parallel_momentum_evolution(species,particles,quad["energy_ratio"],quad["probability"],
                reported["duration_s"],reported["coulomb_log"];start_s=start,background_m_s=carry)
            replay.qualified && reported["qualified"]===true && 0<=row["linear_residual"]<1e-8 || return false
            all(isapprox.(hcat(reported["particle_m2_s"]...),replay.particle_m2_s;rtol=1e-10,atol=0.)) &&
                all(isapprox.(hcat(reported["pair_impulse_kg_m2_s"]...),hcat(replay.pair_impulse_kg_m2_s...);rtol=1e-10,atol=0.)) || return false
            particles=replay.particle_m2_s
            carry=replay.final_background_m_s
        end
        parallel=(;energy_J=energy,particle_m2_s=particles)
        if paired
            expected=paired_panel_parallel_moments(parallel,factors)
            all(k->all(isapprox.(expected[k],row["paired_parallel"][string(k)];rtol=1e-12,atol=0.)),keys(expected)) || return false
            add_surface_parallel_flux!(parallel_out,parallel_in,edges,parallel,net;window=w)
        else
            add_surface_parallel_flux!(parallel_out,parallel_in,edges,parallel,factors.parallel_positive;window=w)
            add_surface_parallel_flux!(parallel_out,parallel_in,edges,parallel,factors.parallel_negative;window=w)
        end
        for j in 1:3
            rates=view(particles,:,j);energies=view(energy,:,j)
            isapprox(net*sum(rates),row["normal_parallel_particles"][j];atol=128eps()*sum(abs,rates)) &&
                isapprox(net*dot(rates,energies),row["normal_parallel_energy"][j];atol=128eps()*dot(abs.(rates),energies)) || return false
        end
    end
    joint=get(p,"joint_normal_spectrum",false)
    for (w,window) in enumerate(("early","late"))
        data=p["perpendicular_spectrum"][window]
        replay_panel_moments!(data["outward"],parallel_out,w,factors.perpendicular) || return false
        replay_panel_moments!(data["inward"],parallel_in,w,factors.perpendicular) || return false
    end
    if joint
        inputs=p["parallel_continuity"]["inputs"]
        joint_shell_directions!(parallel_out,parallel_in,edges,[(;temperature_J=x["temperature_J"]) for x in inputs])
    end
    for (w,window) in enumerate(("early","late"))
        data=p["spectrum"][window]
        replay_panel_moments!(data["outward"],parallel_out,w,nothing) || return false
        replay_panel_moments!(data["inward"],parallel_in,w,nothing) || return false
    end
    true
end

function closed_surface_exchange_replayed(measurement;historical=false)
    radial=get(measurement,"radial_boundary_transfer",nothing)
    radial isa AbstractDict || return false
    face=get(radial,"face",nothing);face isa AbstractDict || return false
    s=get(face,"surface_quadrature",nothing);s isa AbstractDict || return false
    if haskey(face,"return_limitation") || haskey(radial,"donor_projections")
        closed_surface_return_replayed(measurement) || return false
    end
    try
        legacy=historical && s["model"]=="terminal_emitting_surface_normal_spectra_v2"
        historical_midpoint=historical && s["model"]=="terminal_emitting_surface_normal_spectra_v3"
        historical_v4=historical && s["model"]=="terminal_emitting_surface_normal_spectra_v4"
        conforming=s["model"]=="terminal_emitting_surface_normal_spectra_v8"
        paired=conforming || s["model"]=="terminal_emitting_surface_normal_spectra_v7"
        coupled=paired || s["model"]=="terminal_emitting_surface_normal_spectra_v6"
        (coupled || legacy || historical_midpoint || historical_v4 || s["model"]=="terminal_emitting_surface_normal_spectra_v5") &&
            s["geometry_sha256"]==measurement["geometry_sha256"] ||
            return false
        panels=s["panels"];n=s["mesh_faces"];areas=s["mesh_triangle_areas_m2"]
        angle=s["mesh_field_normal_fraction"];flow=s["mesh_bulk_flow"]
        s["angular_cells"]==measurement["resolution"]["surface_angular_cells"] &&
            n==length(areas)==length(angle)==length(flow)>0 && all(x->isfinite(x)&&x>0,areas) && all(x->isfinite(x)&&abs(x)<=1+64eps(),angle) &&
            length(panels)==prod(s["angular_cells"]) &&
            sort(vcat((p["face_ids"] for p in panels)...))==collect(1:n) || return false
        A=sum(areas)
        isapprox(A,face["radial_area_m2"];rtol=1e-12) || return false
        if conforming
            surface=s["traced_magnetic_surface"];coarse,fine=surface["meshes"]
            volume=surface["reference_volume_m3"];fitted=surface["fitted_volume_m3"]
            a=coarse["angles_cos"];b=fine["angles_cos"]
            spread_limit=GK.Coils.L5_CONTOUR_RELATIVE_SPREAD
            all(x->isfinite(x)&&x>0,(volume,fitted,surface["label"])) &&
                isapprox(volume,face["volume_m3"];rtol=1e-12) && abs(fitted/volume-1)<=.01 &&
                isapprox(surface["area_m2"],A;rtol=1e-12) && fine["n"]==2coarse["n"] &&
                length(a)==2coarse["n"]^2 && length(b)==2fine["n"]^2 &&
                all(level->0<=level["relative_return"]<=spread_limit &&
                    0<=level["relative_epoch_spread"]<=spread_limit,(coarse,fine)) &&
                all(x->isfinite(x)&&0<=x<=1,a) && all(x->isfinite(x)&&0<=x<=1,b) &&
                norm(b)/sqrt(length(b))<norm(a)/sqrt(length(a)) && maximum(b)<maximum(a) &&
                maximum(abs,angle)<=128eps(Float64) || return false
        end
        charges=[sp["charge_number"] for sp in face["species"]]
        legacy && any(p->haskey(p,"parallel_continuity"),panels) && return false
        if !legacy
            for p in panels
                parallel_section_replayed(p,charges,measurement["resolution"];historical_midpoint,historical_v4) || return false
                all(x["mass_kg"]==y["mass_kg"] for (x,y) in
                    zip(p["parallel_continuity"]["inputs"],face["species"])) || return false
            end
        end
        if legacy || historical_midpoint || historical_v4
            haskey(s,"background_normal_N_m3") && return false
        else
            mean_force=get(s,"background_normal_N_m3",nothing)
            mean_force isa AbstractVector && length(mean_force)==length(charges) || return false
            for i in eachindex(charges)
                value=scale=0.
                for p in panels
                    transfer=p["parallel_continuity"]["parallel_momentum"]["by_species"][i]["background_transfer_N_m3"]
                    for id in p["face_ids"]
                        term=transfer*areas[id]*angle[id]/A
                        value+=term;scale+=abs(term)
                    end
                end
                FusionConceptStage01.card_number(mean_force[i]) && isfinite(scale) &&
                    abs(mean_force[i]-value)<=1e-10*max(scale,floatmin(Float64)) || return false
            end
        end
        length(s["current_windows"])==length(face["reference_particle_by_window"])==2 || return false
        for (raw,flux) in zip(s["current_windows"],face["reference_particle_by_window"])
            current=closed_surface_current(flux,charges,face["radial_area_m2"])
            current.qualified && raw["qualified"]===true &&
                all(k->isapprox(raw[string(k)],current[k];rtol=1e-12,atol=0.),
                    (:positive_charge_flux_m2_s,:electron_charge_flux_m2_s,:current_A,:relative_residual)) || return false
        end
        if haskey(s,"mean_flux_gradient_m_inv")
            mean_gradient=sum(p["area_m2"]*p["flux_gradient_m_inv"] for p in panels)/face["radial_area_m2"]
            0<mean_gradient<Inf && isapprox(mean_gradient,s["mean_flux_gradient_m_inv"];rtol=1e-12) || return false
            for p in panels
                ratio=p["flux_gradient_m_inv"]/mean_gradient
                0<ratio<Inf && isapprox(ratio,p["field_projection"];rtol=1e-12) &&
                    isapprox([w["normal_electric_field_V_m"] for w in p["parallel_windows"]],
                        ratio.*s["normal_electric_field_V_m"];rtol=1e-12) || return false
            end
        end
        buffer=Array{Float64}(undef,length(face["spectrum_edges_J"]),3,2,6)
        for p in panels
            replay_normal_panel!(buffer,p,face,areas,angle,charges,measurement,coupled,paired) || return false
        end
        for (direction,sign) in (("outward",1.),("inward",-1.)),(key,field) in (("particles","count"),("energy","work"),("second_energy_moment","square"))
            bound=s["bulk_uncertainty"][direction][key]
            all(row->all(x->isfinite(x)&&x>=0,row[field]) && isfinite(row["normal_m_s"]),flow) || return false
            integrated=zeros(3)
            for i in eachindex(flow)
                values=flow[i][field]
                length(values)==3 || return false
                sign*flow[i]["normal_m_s"]>0 || continue
                for j in 1:3
                    integrated[j]+=areas[i]*values[j]
                end
            end
            isapprox(integrated,A.*bound;rtol=1e-10,atol=0) || return false
        end
        for window in ("early","late"),direction in ("outward","inward"),key in ("particles","energy","second_energy_moment")
            reduced=hcat(face["directional_spectrum"][window][direction][key]...)
            integrated=zeros(size(reduced))
            for p in panels
                data=hcat(p["spectrum"][window][direction][key]...)
                all(x->isfinite(x)&&x>=0,data) || return false
                integrated .+= p["area_m2"].*data
            end
            isapprox(integrated,A.*reduced;rtol=1e-10,atol=0) || return false
        end
        true
    catch err
        err isa Union{ArgumentError,KeyError,BoundsError,MethodError,TypeError,DomainError,DimensionMismatch} || rethrow()
        false
    end
end
