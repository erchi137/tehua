"""An explicit collection of finite-volume tally cells with its own BVH.

Cells are not material geometry. They partition the supplied material mesh,
whose actual collision locations and path segments remain authoritative.
Cell volume comes from its oriented faces; no score is divided by a nominal
or rescaled volume. Global overlap/coverage is verified by the constructor
that produces the partition and by each scored material path.
"""
struct SolidTallyPartition
    cells::Vector{TriangleSolid}
    order::Vector{Int}
    nodes::Vector{BoundingNode3}
end

function SolidTallyPartition(cells::Vector{TriangleSolid})
    !isempty(cells) || throw(ArgumentError("nonempty tally partition required"))
    order=collect(eachindex(cells));nodes=BoundingNode3[]
    function build(first,last)
        lo=ntuple(k->minimum(cells[order[i]].nodes[1].lo[k] for i in first:last),3)
        hi=ntuple(k->maximum(cells[order[i]].nodes[1].hi[k] for i in first:last),3)
        index=length(nodes)+1;push!(nodes,BoundingNode3(lo,hi,0,0,first,last))
        if last-first>=6
            axis=argmax(sub3(hi,lo))
            sort!(view(order,first:last);by=i->cells[i].nodes[1].lo[axis]+cells[i].nodes[1].hi[axis])
            middle=(first+last)÷2
            left,right=build(first,middle),build(middle+1,last)
            nodes[index]=BoundingNode3(lo,hi,left,right,first,last)
        end
        index
    end
    build(1,length(cells));SolidTallyPartition(cells,order,nodes)
end

function tally_cell(mesh::SolidTallyPartition,position)
    point=point3(position);stack=Int[1];found=0
    while !isempty(stack)
        node=mesh.nodes[pop!(stack)]
        all(k->node.lo[k]<=point[k]<=node.hi[k],1:3) || continue
        if node.left==0
            for j in node.first:node.last
                i=mesh.order[j]
                contains_point(mesh.cells[i],point) && (found=found==0 ? i : min(found,i))
            end
        else
            push!(stack,node.left,node.right)
        end
    end
    found
end

"""Intersect a physical path with tally cells, retaining uncovered length as bin 0."""
function tally_path_segments(mesh::SolidTallyPartition,position,direction,length_m)
    isfinite(length_m)&&length_m>=0 || throw(ArgumentError("finite nonnegative tally path required"))
    length_m==0 && return Tuple{Int,Float64}[]
    point=point3(position);axis=unit3(direction);stack=Int[1];crossings=[0.,Float64(length_m)]
    while !isempty(stack)
        node=mesh.nodes[pop!(stack)];ray_box(node,point,axis,length_m) || continue
        if node.left==0
            for j in node.first:node.last
                append!(crossings,ray_intersections(mesh.cells[mesh.order[j]],point,axis;max_distance=length_m))
            end
        else
            push!(stack,node.left,node.right)
        end
    end
    sort!(crossings);unique!(crossings)
    segments=Tuple{Int,Float64}[]
    for (a,b) in zip(crossings,crossings[2:end])
        b>a || continue
        cell=tally_cell(mesh,add3(point,mul3(axis,(a+b)/2)))
        if !isempty(segments) && first(last(segments))==cell
            segments[end]=(cell,last(last(segments))+b-a)
        else
            push!(segments,(cell,b-a))
        end
    end
    abs(sum(last,segments)-length_m)<=128eps(Float64)*max(length_m,1.) ||
        error("tally path partition lost track length")
    segments
end

"""Connect actual winding volume partitions to collision and path tallies.

The reported maximum is the largest resolved cell-average. A mesh-refinement
study is still required to bound a continuum peak. Warm-region heat remains
in the transport's independent regional scores and is not relabeled cold.
"""
function winding_tally_partition(assembly; segments_per_winding=nothing)
    length(assembly.winding_meshes)==length(assembly.winding_regions) || throw(DimensionMismatch("winding mesh inventory"))
    all(m->!isempty(m.tally_cells),assembly.winding_meshes) ||
        throw(ArgumentError("winding geometry must include an explicit tally partition"))
    cells=reduce(vcat,[m.tally_cells for m in assembly.winding_meshes]);mesh=SolidTallyPartition(cells)
    counts=length.(getproperty.(assembly.winding_meshes,:tally_cells))
    offsets=cumsum([0;counts]);fine_ranges=[offsets[i]+1:offsets[i+1] for i in eachindex(counts)]
    owner=reduce(vcat,[fill(assembly.winding_regions[i],counts[i]) for i in eachindex(counts)])
    groups=collect(eachindex(cells));ranges=fine_ranges
    if segments_per_winding!==nothing
        segments_per_winding isa Integer && 1<=segments_per_winding<=minimum(counts) &&
            all(m->m.tally_partition==:axial,assembly.winding_meshes) ||
            throw(ArgumentError("macroscopic winding segments require unsplit axial spans"))
        ranges=[(i-1)*segments_per_winding+1:i*segments_per_winding for i in eachindex(counts)]
        for (coil,spans) in enumerate(fine_ranges), (local_index,span) in enumerate(spans)
            groups[span]=first(ranges[coil])+div((local_index-1)*segments_per_winding,length(spans))
        end
    end
    volumes=zeros(last(last(ranges)))
    for i in eachindex(cells)
        volumes[groups[i]]+=cells[i].volume_m3
    end
    function heat_cell(position)
        i=tally_cell(mesh,position)
        i==0 && return 0
        material_region(assembly.geometry,position)==owner[i] ||
            error("winding tally cell lies outside its declared material")
        groups[i]
    end
    function track_cells(position,direction,length_m,region;allow_unassigned=false)
        region in assembly.winding_regions || return [(0,Float64(length_m))]
        segments=tally_path_segments(mesh,position,direction,length_m)
        # Rebased rays and near-grazing facets amplify floating-point error at
        # shared faces. Reattach roundoff-only lengths to the neighboring cell.
        omitted=sum(length for (cell,length) in segments if cell==0;init=0.)
        tolerance=max(4096eps(Float64)*max(norm3(point3(position)),1.),1e-10*length_m)
        allow_unassigned || omitted<=tolerance ||
            throw(DomainError((omitted=omitted,path_length=length_m,position=position,direction=direction,region=region),
                "winding tally partition misses physical path length"))
        if 0<omitted<=tolerance
            first_cell=findfirst(s->first(s)>0,segments)
            if first_cell!==nothing
                neighbor=first(segments[first_cell])
                for j in eachindex(segments)
                    cell,len=segments[j]
                    if cell==0
                        segments[j]=(neighbor,len)
                    else
                        neighbor=cell
                    end
                end
            end
        end
        all(cell==0||owner[cell]==region for (cell,_) in segments) || error("winding path crosses a different coil's tally cell")
        segments_per_winding===nothing ? segments : [(cell==0 ? 0 : groups[cell],len) for (cell,len) in segments]
    end
    (;mesh,volumes_m3=volumes,winding_cell_ranges=ranges,
        cell_material_regions=segments_per_winding===nothing ? owner : repeat(assembly.winding_regions;inner=segments_per_winding),
        voxel_index=heat_cell,voxel_tracks=track_cells,
        nextflight_tracks=(p,d,L,r)->track_cells(p,d,L,r;allow_unassigned=true),
        peak_scope="maximum resolved cell-average; continuum peak requires spatial refinement")
end

function winding_radiation_metrics(results,source_rates_s,tally;irradiation_time_s,sampling_sigma=3.)
    length(results)==length(source_rates_s)>0 && all(x->isfinite(x)&&x>=0,source_rates_s) &&
        sum(source_rates_s)>0 && isfinite(irradiation_time_s)&&irradiation_time_s>0 &&
        isfinite(sampling_sigma)&&sampling_sigma>0 || throw(ArgumentError("physical source rates and exposure required"))
    n=length(tally.volumes_m3);heat=zeros(n);variance_heat=zeros(n);flux=zeros(n);variance_flux=zeros(n)
    unassigned_heat=0.;unassigned_fast=0.
    eV_J=FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    for (r,rate) in zip(results,source_rates_s)
        unassigned_heat+=rate*eV_J*(get(r.voxel_heat_eV_per_source,0,0.)+
            sampling_sigma*get(r.voxel_heat_standard_error_eV,0,0.))
        unassigned_fast+=rate*(get(r.voxel_fast_track_m_per_source,0,0.)+
            sampling_sigma*get(r.voxel_fast_track_standard_error_m,0,0.))
    end
    for (r,rate) in zip(results,source_rates_s),i in 1:n
        volume=tally.volumes_m3[i]
        heat[i]+=rate*eV_J*get(r.voxel_heat_eV_per_source,i,0.)/volume
        variance_heat[i]+=(rate*eV_J*get(r.voxel_heat_standard_error_eV,i,0.)/volume)^2
        flux[i]+=rate*get(r.voxel_fast_track_m_per_source,i,0.)/volume
        variance_flux[i]+=(rate*get(r.voxel_fast_track_standard_error_m,i,0.)/volume)^2
    end
    heat_error=sqrt.(variance_heat);flux_error=sqrt.(variance_flux)
    zero_heat=findall(iszero,heat);zero_fast=findall(iszero,flux)
    # Any bin could own the unresolved path, so include its entire upper score in each bin.
    heat_upper=heat+sampling_sigma*heat_error+unassigned_heat./tally.volumes_m3
    fluence_upper=irradiation_time_s*(flux+sampling_sigma*flux_error+unassigned_fast./tally.volumes_m3)
    # Zero measured response has no finite dose bound unless independently bounded.
    heat_upper[zero_heat].=Inf
    fluence_upper[zero_fast].=Inf
    peak_heat=argmax(heat);peak_flux=argmax(flux)
    (;heat_W_m3=heat,heat_standard_error_W_m3=heat_error,
        fast_flux_m2_s=flux,fast_flux_standard_error_m2_s=flux_error,
        fluence_m2=irradiation_time_s*flux,fluence_standard_error_m2=irradiation_time_s*flux_error,
        resolved_peak_heat_W_m3=heat[peak_heat],resolved_peak_fluence_m2=irradiation_time_s*flux[peak_flux],
        peak_heat_cell=peak_heat,peak_fluence_cell=peak_flux,
        peak_pointwise_heat_upper_W_m3=maximum(heat_upper),
        peak_pointwise_fluence_upper_m2=maximum(fluence_upper),
        unassigned_heat_upper_W=unassigned_heat,unassigned_fast_track_upper_m_s=unassigned_fast,
        zero_heat_cells=zero_heat,zero_fast_flux_cells=zero_fast,
        total_winding_heat_W=dot(heat,tally.volumes_m3),sampling_sigma,
        peak_scope=tally.peak_scope,
        uncertainty_scope="pointwise normal-approximation sampling errors; no simultaneous peak or unobserved-event bound",
        continuum_peak_qualified=false,full_physics_verified_net_gain=false)
end
