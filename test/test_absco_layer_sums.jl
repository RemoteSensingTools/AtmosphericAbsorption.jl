using AtmosphericAbsorption
using Test

# Public weighted layer sums: corner reduction, column selection and
# concatenation, Float64 spectral stencils and compensated node sums.

# A spectral scheme without an implementation.
struct UnimplementedSpectralInterpolation <: AbstractSpectralInterpolation end

const Adapt = AtmosphericAbsorption.Crosssections.Adapt

# A second stencil type, reading the nearest table node of each query, with
# only the stencil methods and an Adapt rule: `interpolate_node_sums!` needs no
# method of its own.
struct NearestNodeStencil{A<:AbstractVector{Int32}} <: AbstractSpectralStencil
    node::A
end
Adapt.adapt_structure(to, stencil::NearestNodeStencil) = NearestNodeStencil(Adapt.adapt(to,stencil.node))
AtmosphericAbsorption.stencil_value(value, stencil::NearestNodeStencil, i) = value(stencil.node[i])
AtmosphericAbsorption.stencil_query_count(stencil::NearestNodeStencil) = length(stencil.node)
AtmosphericAbsorption.stencil_node_range(stencil::NearestNodeStencil) =
    Int(minimum(Array(stencil.node))):Int(maximum(Array(stencil.node)))
function check_absco_layer_sums(arch)
    ν = 6234.5013 .+ 0.002 .* collect(0:7)
    p = [300.,900.]
    t = [200. 220.; 240. 260.; 280. 300.]
    v = [0.,0.05]
    σ = reshape([1.0 + (k % 13)^2/100 for k in 1:96],8,2,3,2)
    reference = AbscoLUT(2,-1,ν,p,t,v,σ;architecture=AtmosphericAbsorption.Architectures.CPU())
    lut = AbscoLUT(2,-1,ν,Float32.(p),Float32.(t),Float32.(v),Float32.(σ);architecture=arch)
    q = vcat(ν[2],(ν[2]+ν[3])/2,(ν[5]+ν[6])/2,ν[6],ν[1]-0.001,ν[end]+0.001)
    pressure = [350.,810.,920.,280.,350.]
    temperature = [241.,275.,310.,195.,241.]
    broadener = [0.001,0.025,0.08,0.0,0.001]
    columns = [2.0 0.0 0.0; 0.0 3.0 0.0; 1.5 0.0 0.0; 0.0 -4.0 0.0; -1.99 0.0 0.0]
    inside = 1:4
    expected = compute_cross_section_profile(reference,q[inside],pressure,temperature;vmr=broadener) * columns

    corners = weighted_absco_corners(lut,pressure,temperature,broadener,columns)
    @test corners isa AbscoCornerWeights{Float32}
    work = AbscoCornerWorkspace()
    reused = @inferred weighted_absco_corners(lut,pressure,temperature,broadener,columns;workspace=work)
    empty_column = weighted_absco_corners(lut,pressure,temperature,broadener,zero(columns[:,1:1]);workspace=work)
    @test isempty(empty_column.weights)
    @test (reused.starts,reused.offsets,reused.weights) == (corners.starts,corners.offsets,corners.weights)
    @test @inferred(ncorner_columns(corners)) == 3
    nodes = absco_node_wavenumbers(lut)
    @test nodes isa Vector{Float64} && nodes == Float64.(Array(lut.ν))
    linear = LinearSpectralInterpolation()
    @test linear isa AbstractSpectralInterpolation
    stencil = @inferred absco_spectral_stencil(linear,lut,q)
    @test stencil isa LinearSpectralStencil{Float32}
    @test spectral_interpolation(stencil) === linear
    lower, fraction = stencil.lower, stencil.fraction
    other = absco_spectral_stencil(linear,nodes,q,Float32)
    @test other.lower == lower && other.fraction == fraction
    @test eltype(lower) === Int32 && eltype(fraction) === Float32
    @test lower[5] == 0 && lower[6] == 0
    @test lower[1] == 2 && fraction[1] == 0
    # The Float64 query is not rounded to the table's value type.
    @test fraction[2] ≈ (q[2]-nodes[2])/(nodes[3]-nodes[2]) atol=1e-6
    @test_throws ArgumentError absco_spectral_stencil(linear,reverse(nodes),q,Float32)
    # Queries on nodes read only that node: ν[2], ν[5:6] and ν[6].
    @test @inferred(stencil_node_range(stencil)) == 2:6
    @test isempty(stencil_node_range(absco_spectral_stencil(linear,nodes,q[5:6],Float32)))
    # Schemes are typed; one without a stencil method is rejected.
    @test_throws MethodError absco_spectral_stencil(UnimplementedSpectralInterpolation(),nodes,q,Float32)

    # Node sums over the band reached by the stencil, then linear interpolation.
    first_node, last_node = first(stencil_node_range(stencil)), last(stencil_node_range(stencil))
    AT = AtmosphericAbsorption.Architectures.array_type(arch)
    native = AT{Float32}(undef,last_node-first_node+1,ncorner_columns(corners))
    @test @inferred(weighted_absco_node_sums!(native,lut,corners,first_node)) === native
    host = Array(native)
    candidate = [stencil_value(k -> host[k-first_node+1,c],stencil,i) for i in inside, c in 1:3]
    @test candidate ≈ expected rtol=4e-7
    @test all(iszero,candidate[:,3])
    # The CPU subcolumn experiment shares the same reduction.
    @test candidate == Array(AtmosphericAbsorption.Crosssections.compute_absco_subcolumns(
        lut,q[inside],pressure,temperature,broadener,columns))
    # The same interpolation on the table's device, outside queries giving zero.
    resampled = AT{Float32}(undef,length(q),3)
    @test @inferred(interpolate_node_sums!(resampled,stencil,native,first_node)) === resampled
    @test Array(resampled)[inside,:] == candidate
    @test all(iszero,Array(resampled)[5:6,:])
    @test_throws ArgumentError interpolate_node_sums!(resampled,stencil,native[2:end,:],first_node+1)
    @test_throws DimensionMismatch interpolate_node_sums!(AT{Float32}(undef,2,3),stencil,native,first_node)
    @test @inferred(stencil_query_count(stencil)) == length(q)
    # A stencil already on the device is used in place, with the same result.
    @test Array(interpolate_node_sums!(similar(resampled),Adapt.adapt(AT,stencil),native,first_node)) ==
        Array(resampled)
    # A second stencil type runs through the same generic method.
    nearest = NearestNodeStencil(Int32[2,5,6])
    @test Array(interpolate_node_sums!(AT{Float32}(undef,3,3),nearest,native,first_node)) ==
        host[[2,5,6] .- first_node .+ 1,:]
    @test_throws DimensionMismatch interpolate_node_sums!(AT{Float32}(undef,2,3),nearest,native,first_node)

    # A batch of stencils pads shorter query grids with outside queries.
    batch = @inferred batch_stencils([stencil,absco_spectral_stencil(linear,nodes,q[2:3],Float32)])
    @test size(batch.lower) == (length(q),2)
    @test batch.lower[:,1] == lower && batch.lower[3:end,2] == zeros(Int32,length(q)-2)
    @test batch.fraction[1:2,2] == fraction[2:3]
    @test stencil_node_range(batch) == stencil_node_range(stencil)
    @test stencil_value(k -> host[k-first_node+1,1],batch,2,2) == candidate[3,1]
    @test_throws ArgumentError batch_stencils([stencil],2)
    # Reused storage gives the batch of new arrays, also after a larger batch wrote there.
    storage, short = StencilBatchStorage{Float32}(), [absco_spectral_stencil(linear,nodes,q[2:3],Float32)]
    batch_stencils!(storage,[stencil,stencil])
    reused, fresh = batch_stencils!(storage,short,length(q)), batch_stencils(short,length(q))
    @test isequal(reused.lower,fresh.lower) && isequal(reused.fraction,fresh.fraction)
    # The larger batch's values do not survive in the padding of the shorter one.
    @test all(iszero,reused.lower[3:end,1]) && all(x -> x === 0.0f0,reused.fraction[3:end,1])
    # Batched stencils index queries per grid, so they have no single query count.
    @test_throws MethodError stencil_query_count(batch)
    @test_throws DimensionMismatch LinearSpectralStencil(Int32[1,2],Float32[0])

    # Selected and concatenated columns evaluate to the same sums.
    picked = @inferred corners[[2,1]]
    joined = @inferred vcat(picked,corners[end])
    @test ncorner_columns(joined) == 3
    swapped = AT{Float32}(undef,size(native,1),3)
    weighted_absco_node_sums!(swapped,lut,joined,first_node)
    @test Array(swapped) == host[:,[2,1,3]]
    @test_throws BoundsError corners[[4]]
    @test_throws DimensionMismatch weighted_absco_node_sums!(AT{Float32}(undef,2,2),lut,corners,first_node)
    @test_throws ArgumentError weighted_absco_node_sums!(AT{Float32}(undef,9,3),lut,corners,1)
    @test_throws DimensionMismatch weighted_absco_corners(lut,pressure[1:2],temperature,broadener,columns)
    @test_throws ArgumentError weighted_absco_corners(lut,[NaN;pressure[2:end]],temperature,broadener,columns)
    @test_throws ArgumentError weighted_absco_corners(lut,pressure,temperature,[1.5;broadener[2:end]],columns)
    @test_throws ArgumentError absco_spectral_stencil(linear,nodes,[NaN],Float32)
    # Nodes must increase strictly, and a linear stencil needs two of them.
    repeated = [nodes[1];nodes[1:end-1]]
    @test_throws ArgumentError absco_spectral_stencil(linear,repeated,q,Float32)
    @test_throws ArgumentError absco_spectral_stencil(linear,nodes[1:1],q,Float32)
    # Corner weights index tables with the same size and thermodynamic axes only.
    smaller = AbscoLUT(2,-1,ν[1:4],Float32.(p),Float32.(t),Float32.(v),Float32.(σ[1:4,:,:,:]);architecture=arch)
    other = weighted_absco_corners(smaller,pressure,temperature,broadener,columns)
    @test_throws DimensionMismatch vcat(corners,other)
    @test_throws DimensionMismatch weighted_absco_node_sums!(AT{Float32}(undef,2,3),lut,other,first_node)
    shifted = AbscoLUT(2,-1,ν,Float32.(p .+ 10),Float32.(t),Float32.(v),Float32.(σ);architecture=arch)
    moved = weighted_absco_corners(shifted,pressure,temperature,broadener,columns)
    @test_throws DimensionMismatch vcat(corners,moved)
    @test_throws DimensionMismatch weighted_absco_node_sums!(AT{Float32}(undef,2,3),lut,moved,first_node)
    # The same axes with other cross sections share the corner layout.
    scaled = AbscoLUT(2,-1,ν,Float32.(p),Float32.(t),Float32.(v),2 .* Float32.(σ);architecture=arch)
    @test ncorner_columns(vcat(corners,weighted_absco_corners(scaled,pressure,temperature,broadener,columns))) == 6
    # A query on the last node reads the last interval with weight one.
    last_stencil = absco_spectral_stencil(linear,nodes,[nodes[end]],Float32)
    @test last_stencil.lower == [length(nodes)-1] && last_stencil.fraction == [1]
    @test stencil_node_range(last_stencil) == length(nodes)-1:length(nodes)
    # A one-node band: a query on its node reads only that node.
    on_node = LinearSpectralStencil(Int32[1,0],Float32[0,0])
    @test Array(interpolate_node_sums!(AT{Float32}(undef,2,1),on_node,AT(fill(5f0,1,1)),1)) == reshape(Float32[5,0],2,1)
end

# A table on a device rejects host output.
function check_absco_layer_sums_device(arch)
    ν = 6234.5013 .+ 0.002 .* collect(0:7)
    lut = AbscoLUT(2,-1,ν,Float32[300,900],Float32[200 220; 240 260; 280 300],Float32[0,0.05],
                   ones(Float32,8,2,3,2);architecture=arch)
    corners = weighted_absco_corners(lut,[350.],[241.],[0.001],ones(1,1))
    @test_throws ArgumentError weighted_absco_node_sums!(zeros(Float32,2,1),lut,corners,1)
    AT = AtmosphericAbsorption.Architectures.array_type(arch)
    stencil = absco_spectral_stencil(LinearSpectralInterpolation(),lut,ν[2:3])
    @test_throws ArgumentError interpolate_node_sums!(zeros(Float32,2,1),stencil,AT(ones(Float32,8,1)),1)
    # A device stencil is copied back for host output and host node sums.
    @test interpolate_node_sums!(zeros(Float32,2,1),Adapt.adapt(AT,stencil),ones(Float32,8,1),1) == ones(Float32,2,1)
end

# Non-uniform nodes: spacings vary by ±25 % around `h` (wider ratios would be table gaps).
nonuniform_nodes(start, h, n) = start .+ h .* cumsum([0.0; [1 + 0.25 * sin(1.7i) for i in 1:n-1]])

# Catmull–Rom (Bessel-tangent) stencils: accuracy, exactness, ends, gaps and
# the generic node-sum path.
function check_catmull_rom_stencil(arch)
    cr, linear = CatmullRomSpectralInterpolation(), LinearSpectralInterpolation()
    @test cr isa AbstractSpectralInterpolation
    @test spectral_stencil_reach(cr) == (1,1) && spectral_stencil_reach(linear) == (0,0)
    f(x) = sin(x / 0.7) + 0.3cos(x / 0.23)
    # Third-order convergence on non-uniform nodes, and far below linear.
    errors = map((0.02,0.01)) do h
        nodes = nonuniform_nodes(13000.0,h,400)
        q = range(nodes[3],nodes[end-2];length=2001)
        s = absco_spectral_stencil(cr,nodes,collect(q),Float64)
        l = absco_spectral_stencil(linear,nodes,collect(q),Float64)
        y = f.(nodes)
        value(st) = [stencil_value(k -> y[k],st,i) for i in eachindex(q)]
        maximum(abs,value(s) .- f.(q)), maximum(abs,value(l) .- f.(q))
    end
    @test errors[1][1] < 0.1errors[1][2]
    @test 6 < errors[1][1] / errors[2][1] < 11
    # Exact for quadratics, a partition of unity and node-exact, on non-uniform nodes.
    nodes = nonuniform_nodes(13000.0,0.01,12)
    q = sort!(vcat(nodes[2:end-1],[(nodes[i]+nodes[i+1])/2 for i in 2:length(nodes)-2],
                   [nodes[i] + 0.3(nodes[i+1]-nodes[i]) for i in 2:length(nodes)-2]))
    s64 = absco_spectral_stencil(cr,nodes,q,Float64)
    @test s64 isa CatmullRomSpectralStencil{Float64}
    @test spectral_interpolation(s64) === cr
    quadratic(x) = 2.0 - 3.0(x - 13000.05) + 40.0(x - 13000.05)^2
    @test maximum(abs,[stencil_value(k -> quadratic(nodes[k]),s64,i) - quadratic(q[i]) for i in eachindex(q)]) < 1e-9
    @test maximum(abs,vec(sum(s64.weights;dims=1)) .- 1) < 1e-14
    s32 = @inferred absco_spectral_stencil(cr,nodes,q,Float32)
    @test eltype(s32.weights) === Float32 && eltype(s32.lower) === Int32
    @test maximum(abs,vec(sum(Float64.(s32.weights);dims=1)) .- 1) < 4eps(Float32)
    on = findall(in(nodes),q)
    @test all(i -> sort(abs.(s32.weights[:,i])) == Float32[0,0,0,1],on)
    # The same brackets and stored weights must work for descending and
    # nonmonotone queries, including long jumps and repeated nodes.
    for order in (reverse(eachindex(q)), [1,length(q),5,5,2,8,4,9,3])
        reordered = absco_spectral_stencil(cr,nodes,q[order],Float32)
        @test reordered.lower == s32.lower[order]
        @test isequal(reordered.weights,s32.weights[:,order])
    end
    # On uniform nodes the weights are those of the Catmull–Rom spline.
    uniform = collect(13000.0:0.01:13000.1)
    mid = absco_spectral_stencil(cr,uniform,[(uniform[4]+uniform[5])/2],Float64)
    @test mid.lower == Int32[4]
    @test mid.weights[:,1] ≈ [-1,9,9,-1] ./ 16 atol=1e-8
    # Ends: queries need one node beyond their bracket; outside the table is zero.
    @test_throws ArgumentError absco_spectral_stencil(cr,nodes,[(nodes[1]+nodes[2])/2],Float32)
    @test_throws ArgumentError absco_spectral_stencil(cr,nodes,[nodes[end]],Float32)
    edges = absco_spectral_stencil(cr,nodes,[nodes[2],nodes[end-1],nodes[1]-1,nodes[end]+1],Float32)
    @test edges.lower == Int32[2,length(nodes)-2,0,0]
    @test edges.weights[:,2] == Float32[0,0,1,0] && all(iszero,edges.weights[:,3:4])
    @test stencil_node_range(edges) == 1:length(nodes)
    @test_throws ArgumentError absco_spectral_stencil(cr,nodes[1:3],[nodes[2]],Float32)
    # A gap in the nodes (an interval far wider than its neighbours) is an end.
    gapped = [nodes[1:6]; nodes[7:end] .+ 1.0]
    @test_throws ArgumentError absco_spectral_stencil(cr,gapped,[(gapped[5]+gapped[6])/2],Float32)
    @test absco_spectral_stencil(cr,gapped,[(gapped[3]+gapped[4])/2],Float32).lower == Int32[3]
    @test_throws DimensionMismatch CatmullRomSpectralStencil(Int32[1,2],zeros(Float32,4,3))

    # Node sums of an ABSCO table interpolated with the generic kernel.
    ν = nonuniform_nodes(6234.5,0.002,10)
    p = [300.,900.]
    t = [200. 220.; 240. 260.; 280. 300.]
    v = [0.,0.05]
    σ = reshape([1.0 + (k % 13)^2/100 for k in 1:120],10,2,3,2)
    reference = AbscoLUT(2,-1,ν,p,t,v,σ;architecture=AtmosphericAbsorption.Architectures.CPU())
    lut = AbscoLUT(2,-1,ν,Float32.(p),Float32.(t),Float32.(v),Float32.(σ);architecture=arch)
    q = vcat(ν[2],(ν[3]+ν[4])/2,ν[5] + 0.3(ν[6]-ν[5]),ν[9],ν[1]-0.001,ν[end]+0.001)
    pressure = [350.,810.,920.,280.]
    temperature = [241.,275.,310.,195.]
    broadener = [0.001,0.025,0.08,0.0]
    columns = [2.0 0.0; 0.0 3.0; 1.5 0.0; 0.0 -4.0]
    stencil = @inferred absco_spectral_stencil(cr,lut,q)
    @test stencil isa CatmullRomSpectralStencil{Float32}
    @test @inferred(stencil_node_range(stencil)) == 1:10
    @test @inferred(stencil_query_count(stencil)) == length(q)
    # Interpolation is linear in the node values: interpolating each layer's
    # cross-section and summing equals interpolating the weighted node sums.
    layers = compute_cross_section_profile(reference,ν,pressure,temperature;vmr=broadener)
    s = absco_spectral_stencil(cr,ν,q,Float64)
    expected = [stencil_value(k -> layers[k,j],s,i) for i in eachindex(q), j in eachindex(pressure)] * columns
    corners = weighted_absco_corners(lut,pressure,temperature,broadener,columns)
    AT = AtmosphericAbsorption.Architectures.array_type(arch)
    native = AT{Float32}(undef,length(ν),ncorner_columns(corners))
    weighted_absco_node_sums!(native,lut,corners,1)
    out = AT{Float32}(undef,length(q),ncorner_columns(corners))
    @test @inferred(interpolate_node_sums!(out,stencil,native,1)) === out
    @test Array(out) ≈ expected rtol=2e-6
    @test all(iszero,Array(out)[5:6,:])
    host = Array(native)
    @test Array(out) == [stencil_value(k -> host[k,c],stencil,i) for i in eachindex(q), c in 1:2]
    @test_throws ArgumentError interpolate_node_sums!(out,stencil,native[2:end,:],2)
    @test Array(interpolate_node_sums!(similar(out),Adapt.adapt(AT,stencil),native,1)) == Array(out)
    # The subcolumn lookup with the same scheme gives the same sums.
    inside = 1:4
    @test Array(AtmosphericAbsorption.Crosssections.compute_absco_subcolumns(
        lut,q[inside],pressure,temperature,broadener,columns;spectral_interpolation=cr)) ≈ Array(out)[inside,:] rtol=1e-6
    # Batches pad shorter grids with outside queries of zero weight.
    batch = @inferred batch_stencils([stencil,absco_spectral_stencil(cr,lut,q[2:3])])
    @test size(batch.lower) == (length(q),2) && size(batch.weights) == (4,length(q),2)
    @test batch.lower[:,1] == stencil.lower && all(iszero,batch.lower[3:end,2])
    @test stencil_value(k -> host[k,1],batch,2,2) == Array(out)[3,1]
    @test stencil_node_range(batch) == stencil_node_range(stencil)
    @test_throws MethodError stencil_query_count(batch)
    storage, short = StencilBatchStorage{Float32}(), [absco_spectral_stencil(cr,lut,q[2:3])]
    batch_stencils!(storage,[stencil,stencil])
    reused, fresh = batch_stencils!(storage,short,length(q)), batch_stencils(short,length(q))
    @test isequal(reused.lower,fresh.lower) && isequal(reused.weights,fresh.weights)
    @test all(iszero,reused.lower[3:end,1]) && all(x -> x === 0.0f0,reused.weights[:,3:end,1])
    # Validated nodes give the same stencil as a plain node vector.
    validated = SpectralNodes(lut)
    @test validated == ν && !any(validated.gap)
    @test absco_spectral_stencil(cr,validated,q,Float32).weights == stencil.weights
    @test_throws ArgumentError SpectralNodes([1.0,1.0,2.0])
end

# The window-level gap query: a linear lookup reads only its bracketing
# intervals, Catmull–Rom one more on each side; ends outside the table read
# no interval there. Validated nodes check only the range ends before a
# stencil is built, and a grid outside the table still throws. Host only: the
# gap query and stencils read host nodes, so the table is built on the CPU even
# when the GPU suite includes this file.
function check_spectral_gap_query()
    linear, cr = LinearSpectralInterpolation(), CatmullRomSpectralInterpolation()
    segment_a, segment_b = collect(6200.0:0.01:6200.5), collect(6205.0:0.01:6206.0)
    nodes = SpectralNodes([segment_a; segment_b])
    gap = length(segment_a)
    @test findall(nodes.gap) == [gap]
    @test crosses_spectral_gap(nodes,6200.2,6205.5,linear)
    @test !crosses_spectral_gap(nodes,6205.0,6205.5,linear)
    @test !crosses_spectral_gap(nodes,6205.005,6205.5,linear)
    @test crosses_spectral_gap(nodes,6205.005,6205.5,cr)
    @test !crosses_spectral_gap(nodes,6205.015,6205.5,cr)
    @test crosses_spectral_gap(nodes,6200.495,6200.495,cr) && !crosses_spectral_gap(nodes,6200.485,6200.485,linear)
    @test !crosses_spectral_gap(nodes,6100.0,6100.0,cr) && !crosses_spectral_gap(nodes,6300.0,6300.0,linear)
    @test_throws ArgumentError crosses_spectral_gap(nodes,6205.5,6205.0,linear)
    p, t, v = [300.,900.], [200. 220.; 240. 260.; 280. 300.], [0.,0.05]
    ν = nodes.ν
    σ = reshape([1.0 + (k % 13)^2/100 + 0.001k for k in 1:length(ν)*12],length(ν),2,3,2)
    lut = AbscoLUT(2,-1,ν,p,t,v,σ;architecture=AtmosphericAbsorption.Architectures.CPU())
    subcolumns(grid; kw...) = AtmosphericAbsorption.Crosssections.compute_absco_subcolumns(
        lut,grid,[400.0],[250.0],[0.01],ones(1,1);spectral_interpolation=cr,kw...)
    inside = collect(range(6205.03,6205.5;length=20))
    @test subcolumns(inside;spectral_nodes=nodes) == subcolumns(inside)
    @test_throws "outside ABSCO coverage" subcolumns([6206.5];spectral_nodes=nodes)
    @test_throws ArgumentError subcolumns(collect(range(6205.003,6205.5;length=20));spectral_nodes=nodes)
    return nothing
end

# A table whose wavenumbers live on the device is refused with the remedy;
# Float64 wavenumbers with Float32 cross sections stay on the host and work.
function check_subcolumns_host_wavenumbers(arch)
    ν, p, t, v = collect(6200.0:0.01:6200.5), [300.,900.], [200. 220.; 240. 260.; 280. 300.], [0.,0.05]
    σ = reshape([1.0 + (k % 13)^2/100 + 0.001k for k in 1:length(ν)*12],length(ν),2,3,2)
    subcolumns(lut) = AtmosphericAbsorption.Crosssections.compute_absco_subcolumns(
        lut,collect(range(6200.1,6200.4;length=7)),[400.0],[250.0],[0.01],ones(1,1))
    @test_throws "architecture=CPU()" subcolumns(AbscoLUT(2,-1,ν,p,t,v,σ;architecture=arch))
    host = subcolumns(AbscoLUT(2,-1,ν,p,t,v,σ;architecture=AtmosphericAbsorption.Architectures.CPU()))
    mixed = AbscoLUT(2,-1,ν,Float32.(p),Float32.(t),Float32.(v),Float32.(σ);architecture=arch)
    @test mixed.ν isa Vector{Float64}
    @test Array(subcolumns(mixed)) ≈ host rtol=SUBCOLUMN_FLOAT32_RTOL
    return nothing
end
const SUBCOLUMN_FLOAT32_RTOL = 1e-5

# A gap in the first or last interval of a node vector, and a band next to a
# gap between two table segments: every path throws instead of reading across
# the gap (the review repro of a band-view stencil that did not).
function check_catmull_rom_gaps(arch=AtmosphericAbsorption.Architectures.CPU())
    cr = CatmullRomSpectralInterpolation()
    nodes = 13000.0 .+ 0.01 .* cumsum([0.0; [1 + 0.25*sin(1.7i) for i in 1:39]])
    first_gap = [nodes[1]-1.0; nodes]
    @test SpectralNodes(first_gap).gap[1] && !any(SpectralNodes(first_gap).gap[2:end])
    @test_throws ArgumentError absco_spectral_stencil(cr,first_gap,[(first_gap[2]+first_gap[3])/2],Float64)
    last_gap = [nodes; nodes[end]+1.0]
    @test SpectralNodes(last_gap).gap[end]
    @test_throws ArgumentError absco_spectral_stencil(cr,last_gap,[(last_gap[end-2]+last_gap[end-1])/2],Float64)
    segment_a, segment_b = collect(6200.0:0.01:6200.5), collect(6205.0:0.01:6206.0)
    ν = [segment_a; segment_b]
    n = length(ν)
    p, t, v = [300.,900.], [200. 220.; 240. 260.; 280. 300.], [0.,0.05]
    σ = reshape([1.0 + (k % 13)^2/100 + 0.001k for k in 1:n*12],n,2,3,2)
    lut = AbscoLUT(2,-1,ν,p,t,v,σ;architecture=arch)
    # The first query lies in the first interval of segment B.
    grid = collect(range(6205.003,6205.5;length=20))
    subcolumns(; kw...) = AtmosphericAbsorption.Crosssections.compute_absco_subcolumns(
        lut,grid,[400.0],[250.0],[0.01],ones(1,1);spectral_interpolation=cr,kw...)
    @test_throws ArgumentError absco_spectral_stencil(cr,lut,grid)
    @test_throws ArgumentError absco_spectral_stencil(cr,SpectralNodes(lut),grid,Float64)
    @test_throws ArgumentError subcolumns()
    @test_throws ArgumentError subcolumns(spectral_band=length(segment_a):n,spectral_nodes=SpectralNodes(lut))
    # Away from the gap all three paths agree.
    inside = collect(range(6205.03,6205.5;length=20))
    sums = Array(AtmosphericAbsorption.Crosssections.compute_absco_subcolumns(
        lut,inside,[400.0],[250.0],[0.01],ones(1,1);spectral_interpolation=cr))
    stencil = absco_spectral_stencil(cr,lut,inside)
    band = stencil_node_range(stencil)
    corners = weighted_absco_corners(lut,[400.0],[250.0],[0.01],ones(1,1))
    AT = AtmosphericAbsorption.Architectures.array_type(arch)
    native = AT{Float64}(undef,length(band),1)
    weighted_absco_node_sums!(native,lut,corners,first(band))
    @test sums ≈ Array(interpolate_node_sums!(AT{Float64}(undef,length(inside),1),stencil,native,first(band))) rtol=1e-12
end

@testset "Public weighted ABSCO layer sums" begin
    check_absco_layer_sums(AtmosphericAbsorption.Architectures.CPU())
end

@testset "Catmull–Rom ABSCO spectral stencil" begin
    check_catmull_rom_stencil(AtmosphericAbsorption.Architectures.CPU())
    check_catmull_rom_gaps()
    check_spectral_gap_query()
end
