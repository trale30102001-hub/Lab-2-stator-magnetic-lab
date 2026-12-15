# Parameterised 48-slot stator, SI. Slot-shoe transition is a modelling approximation.
using GridapGmsh
const gmsh = GridapGmsh.gmsh
function build_stator(h, path; sector=false)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("stator48")
    occ = gmsh.model.occ
    disk(r) = occ.addDisk(0.0, 0.0, 0.0, r, r)
    ring(a, b) = first(occ.cut([(2, disk(b))], [(2, disk(a))])[1])[2]
    yoke = ring(0.20075, 0.245)
    teeth = ring(0.165, 0.20075)
    slots = Tuple{Int,Int}[]
    for j in 0:47
        angle = 2pi * j / 48
        # semicircular closed bottom R7 reaches radius 200.75 mm.
        rect = occ.addRectangle(0.167, -0.007, 0.0, 0.02675, 0.014)
        cap = occ.addDisk(0.19375, 0.0, 0.0, 0.007, 0.007)
        mouth = occ.addRectangle(0.164, -0.001, 0.0, 0.004, 0.002)
        shape = occ.fuse([(2, rect)], [(2, cap), (2, mouth)])[1]
        occ.rotate(shape, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, angle)
        append!(slots, shape)
    end
    teeth_entities = occ.cut([(2, teeth)], slots)[1]
    notches = Tuple{Int,Int}[]
    for j in 0:11
        shape = occ.fuse(
            [(2, occ.addRectangle(0.239, -0.003, 0.0, 0.008, 0.006))],
            [(2, occ.addDisk(0.239, 0.0, 0.0, 0.003, 0.003))],
        )[1]
        occ.rotate(shape, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 2pi * j / 12)
        append!(notches, shape)
    end
    yoke_entities = occ.cut([(2, yoke)], notches)[1]
    plus = ring(0.150, 0.160)
    minus = ring(0.250, 0.260)
    outer = disk(0.320)
    if sector
        pts = [
            occ.addPoint(x, y, 0.0) for
            (x, y) in ((0.0, 0.0), (0.6, 0.0), (0.6 * cos(pi / 6), 0.6 * sin(pi / 6)))
        ]
        curves = [occ.addLine(pts[j], pts[mod1(j + 1, 3)]) for j in 1:3]
        wedge = occ.addPlaneSurface([occ.addCurveLoop(curves)])
        trim(es) = occ.intersect(es, [(2, wedge)], -1, true, false)[1]
        yoke_entities = trim(yoke_entities)
        teeth_entities = trim(teeth_entities)
        plus = trim([(2, plus)])[1][2]
        minus = trim([(2, minus)])[1][2]
        outer = trim([(2, outer)])[1][2]
        occ.remove([(2, wedge)], true)
    end
    objects = [yoke_entities; teeth_entities; [(2, plus), (2, minus)]]
    allparts, maps = occ.fragment(objects, [(2, outer)])
    occ.synchronize()
    ny = length(yoke_entities)
    nt = length(teeth_entities)
    tagsfor(ids) = unique([tag for idx in ids for (dim, tag) in maps[idx] if dim == 2])
    groups = [
        ("yoke", tagsfor(1:ny)),
        ("teeth", tagsfor((ny + 1):(ny + nt))),
        ("coil_plus", tagsfor([ny + nt + 1])),
        ("coil_minus", tagsfor([ny + nt + 2])),
    ]
    used = reduce(vcat, [x[2] for x in groups])
    air = setdiff([tag for (dim, tag) in allparts if dim == 2], used)
    push!(groups, ("air", air))
    for (name, tags) in groups
        gmsh.model.addPhysicalGroup(2, tags, -1, name)
    end
    boundary = gmsh.model.getBoundary(allparts, true, false, false)
    gmsh.model.addPhysicalGroup(
        1,
        [
            tag for (dim, tag) in boundary if
            dim == 1 && (!sector || hypot(occ.getCenterOfMass(1, tag)[1:2]...) > 0.31)
        ],
        -1,
        "outer_boundary",
    )
    gmsh.option.setNumber("Mesh.MeshSizeMax", h)
    gmsh.option.setNumber("Mesh.MeshSizeMin", min(h / 3, 0.0005))
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 48)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.model.mesh.generate(2)
    gmsh.write(path)
    # Save machine-readable cell triangles for accurate independent plotting.
    nodeTags, coords, _ = gmsh.model.mesh.getNodes()
    nmap = Dict(Int(t) => i for (i, t) in enumerate(nodeTags))
    open(replace(path, ".msh" => "_nodes.csv"), "w") do io
        println(io, "id,x_m,y_m")
        for (i, tag) in enumerate(nodeTags)
            println(io, "$(tag),$(coords[3i-2]),$(coords[3i-1])")
        end
    end
    open(replace(path, ".msh" => "_triangles.csv"), "w") do io
        println(io, "region,n1,n2,n3")
        for (name, tags) in groups, tag in tags
            types, _, nodes = gmsh.model.mesh.getElements(2, tag)
            for (typ, nn) in zip(types, nodes)
                typ == 2 || error("Expected first-order triangles")
                for i in 1:3:length(nn)
                    println(io, "$name,$(nn[i]),$(nn[i+1]),$(nn[i+2])")
                end
            end
        end
    end
    gmsh.finalize()
    println("MESH DONE h=$h $path")
    return flush(stdout)
end
if abspath(PROGRAM_FILE) == @__FILE__
    root = joinpath(@__DIR__, "..", "meshes")
    mkpath(root)
    for (name, h) in (("coarse", 0.010), ("medium", 0.007), ("fine", 0.005))
        path = joinpath(root, "sector_$name.msh")
        isfile(path) && error("Mesh exists: $path. Move it before deliberate regeneration.")
        build_stator(h, path; sector=true)
    end
end
