-- SPDX-FileCopyrightText: 2026 Giovanni MARIANO
--
-- SPDX-License-Identifier: MPL-2.0

local geometry = [[Void transport smoke
c
1 0 -1 imp:n=1 imp:p=1
99 0 1 imp:n=0 imp:p=0

1 s 0 0 0 2
]]

local path = os.tmpname()
local file = assert(io.open(path, "w"))
file:write("directory\n1001.80c 1.0 dummy.ace 0 1 1 1 0 0 2.5301e-8\n")
file:close()
local xsdir = alea.nuc_load_xsdir(path)
os.remove(path)
local system = alea.load_mcnp_string(geometry)

local prepared = alea.source_prepare({
    particle = "neutron",
    space = {type = "point", position = {0, 0, 0}},
    angle = {type = "isotropic"},
    energy = {type = "mono", value = 14.1},
    time = {type = "constant", value = 0.5},
})
assert(not pcall(alea.source_prepare, {
    kind = "box_isotropic", lower = {0, 0, 0}, upper = {1, 1, 1},
    energy = 14.1,
}))
local preview = alea.sample_source(prepared, 4, 17, 6)
assert(#preview.position == 4 and preview.history_id[1] == 6)
assert(preview.energy[4] == 14.1 and preview.time[1] == 0.5)
assert(preview.particle[1] == 0)
for i = 1, 4 do
    assert(preview.position[i][1] == 0 and preview.position[i][2] == 0)
    local d = preview.direction[i]
    assert(math.abs(d[1]*d[1] + d[2]*d[2] + d[3]*d[3] - 1) < 1e-12)
end

do
    local function biased_source()
        return {
            space = {type = "box", lower = {0, -2, -1}, upper = {3, 2, 1}},
            angle = {type = "isotropic", sphere_bias = {
                center = {5.5, 0, 0}, radius = 2.17, fraction = 0.8,
            }},
            energy = {type = "lines", values = {2.45, 14.1}, weights = {1, 3}},
            time = 0.5, weight = 2.5,
        }
    end

    local function assert_same_sample(a, i, b, j)
        for _, field in ipairs({"position", "direction"}) do
            for k = 1, 3 do assert(a[field][i][k] == b[field][j][k]) end
        end
        for _, field in ipairs({"energy", "time", "weight", "particle", "history_id"}) do
            assert(a[field][i] == b[field][j])
        end
    end

    local spec = biased_source()
    local bias = spec.angle.sphere_bias
    local samples = alea.sample_source(alea.source_prepare(spec), 4096, 73, 1000)
    local replay = alea.sample_source(spec, 12, 73, 1008)
    for i = 1, 12 do assert_same_sample(samples, i + 8, replay, i) end

    local near = {hits = 0, expected = 0, variance = 0}
    local far = {hits = 0, expected = 0, variance = 0}
    local cone_coordinate = 0
    for i, point in ipairs(samples.position) do
        local dx, dy, dz = bias.center[1] - point[1], -point[2], -point[3]
        local distance = math.sqrt(dx*dx + dy*dy + dz*dz)
        local cutoff = math.sqrt(1 - (bias.radius / distance)^2)
        local p = (1 - cutoff) / 2
        local d = samples.direction[i]
        assert(math.abs(d[1]^2 + d[2]^2 + d[3]^2 - 1) < 1e-12)
        local mu = (dx*d[1] + dy*d[2] + dz*d[3]) / distance
        local density_ratio = 1 - bias.fraction
        local hit_probability = bias.fraction + density_ratio * p
        local group = point[1] > 1.5 and near or far
        group.expected = group.expected + hit_probability
        group.variance = group.variance + hit_probability * (1 - hit_probability)
        if mu >= cutoff then
            density_ratio = density_ratio + bias.fraction / p
            group.hits = group.hits + 1
            cone_coordinate = cone_coordinate + (mu - cutoff) / (1 - cutoff)
        end
        assert(math.abs(samples.weight[i] - spec.weight / density_ratio) < 1e-12)
    end
    for _, group in ipairs({near, far}) do
        assert(math.abs(group.hits - group.expected) < 6 * math.sqrt(group.variance))
    end
    assert(math.abs(cone_coordinate / (near.hits + far.hits) - 0.5) < 0.025)

    bias.fraction = 0
    local zero = alea.sample_source(alea.source_prepare(spec), 32, 73, 1000)
    spec.angle.sphere_bias = nil
    local analogue = alea.sample_source(spec, 32, 73, 1000)
    for i = 1, 32 do assert_same_sample(zero, i, analogue, i) end

    spec = biased_source()
    for _, position in ipairs({{5.5, 0, 0}, {5.5, 2.17, 0}}) do
        spec.space = {type = "point", position = position}
        local fallback = alea.sample_source(spec, 512, 73)
        assert(fallback.history_id[1] == 0)
        local sum = {0, 0, 0}
        for i, d in ipairs(fallback.direction) do
            assert(fallback.weight[i] == spec.weight)
            for k = 1, 3 do sum[k] = sum[k] + d[k] end
        end
        for k = 1, 3 do assert(math.abs(sum[k] / 512) < 0.12) end
    end

    spec.space = {type = "point", position = {0, 0, 0}}
    local launched = alea.sample_source(spec, 16, 73, 1000)
    local total_weight = 0
    for _, weight in ipairs(launched.weight) do total_weight = total_weight + weight end
    local result = alea.transport_run(system, xsdir, {
        histories = 16, seed = 73, history_offset = 1000, source = spec,
        tallies = {{score = "track_length"}},
    })
    assert(result.leaked == 16)
    assert(math.abs(result.tallies[1].sum[1] - 2 * total_weight) < 1e-10)

    for _, value in ipairs({false, 0, "invalid"}) do
        spec = biased_source()
        spec.angle.sphere_bias = value
        assert(not pcall(alea.source_prepare, spec))
    end
    for _, invalid in ipairs({
        {"center"}, {"center", false}, {"center", {5.5, 0}},
        {"center", {5.5, 0, 0, 0}}, {"center", {5.5, false, 0}},
        {"center", {5.5, 0/0, 0}}, {"center", {5.5, 0, -math.huge}},
        {"radius"}, {"radius", false}, {"radius", 0}, {"radius", -1},
        {"radius", 0/0}, {"radius", math.huge},
        {"fraction"}, {"fraction", false}, {"fraction", -0.1},
        {"fraction", 1}, {"fraction", 1.1}, {"fraction", 0/0},
        {"fraction", math.huge},
    }) do
        spec = biased_source()
        spec.angle.sphere_bias[invalid[1]] = invalid[2]
        assert(not pcall(alea.source_prepare, spec), "invalid sphere_bias " .. invalid[1])
    end
    spec = biased_source()
    spec.angle.type = "monodirectional"
    spec.angle.direction = {1, 0, 0}
    assert(not pcall(alea.source_prepare, spec))
    spec.sphere_bias = spec.angle.sphere_bias
    spec.angle.sphere_bias = nil
    assert(not pcall(alea.source_prepare, spec))
end

local lines = alea.source_prepare({
    space = {type = "point", position = {0, 0, 0}},
    angle = {type = "isotropic"},
    energy = {type = "lines", values = {2.45, 14.1}, weights = {1, 3}},
})
local line_samples = alea.sample_source(lines, 64, 37)
for _, energy in ipairs(line_samples.energy) do
    assert(energy == 2.45 or energy == 14.1)
end
for _, angle in ipairs({
    {type = "cone", direction = {0, 0, 1}, half_angle = math.pi / 3},
    {type = "cosine", direction = {0, 0, 1}},
    {type = "tabulated_mu", direction = {0, 0, 1},
     mu = {0, 1}, pdf = {0, 2}, interpolation = "linear"},
}) do
    local source = alea.source_prepare({
        space = {type = "point", position = {1, 0, 0}},
        angle = angle, energy = 14.1,
    })
    local samples = alea.sample_source(source, 10, 19)
    for _, direction in ipairs(samples.direction) do
        assert(direction[3] >= 0 and direction[3] <= 1)
    end
end
local radial = alea.source_prepare({
    space = {type = "line", start = {1, 0, 0}, ["end"] = {2, 0, 0}},
    angle = {type = "radial", origin = {0, 0, 0}, inward = true},
    energy = 14.1,
})
assert(alea.sample_source(radial, 1, 19).direction[1][1] == -1)
local tokamak = alea.source_prepare({
    space = {type = "tokamak_rz", r_edges = {0, 1, 2}, z_edges = {0, 1, 2},
             emissivity = {{1, 0}, {1, 1}}, phi_min = 0,
             phi_max = math.pi / 2},
    angle = {type = "isotropic"}, energy = 14.1,
})
assert(math.abs(alea.source_integrated_emissivity(tokamak) - 1.75*math.pi) < 1e-12)
local plasma = alea.sample_source(tokamak, 1000, 73)
local outer = 0
for _, point in ipairs(plasma.position) do
    local r2 = point[1]^2 + point[2]^2
    assert(point[1] >= -1e-14 and point[2] >= -1e-14)
    assert(not (r2 < 1 and point[3] >= 1))
    if r2 >= 1 then outer = outer + 1 end
end
assert(math.abs(outer / 1000 - 6 / 7) < 0.05)
assert(not pcall(alea.source_prepare, {
    space = {type = "tokamak_rz", r_edges = {0, 1}, z_edges = {0, 1, 2},
             emissivity = {{1}}},
    angle = {type = "isotropic"}, energy = 14.1,
}))
collectgarbage("collect")
local energy_pdf = alea.source_prepare({
    space = {type = "point", position = {0, 0, 0}},
    angle = {type = "isotropic"},
    energy = {type = "tabulated", values = {1, 3},
              pdf = {1, 1}, interpolation = "linear"},
})
local sampled_energy = alea.sample_source(energy_pdf, 100, 42).energy
for _, value in ipairs(sampled_energy) do
    assert(value >= 1 and value <= 3)
end
local mixture = alea.source_prepare({
    type = "mixture", components = {
        {strength = 1, source = {
            particle = "neutron", space = {type = "point", position = {0, 0, 0}},
            angle = {type = "isotropic"}, energy = 2}},
        {strength = 3, source = {
            particle = "photon", space = {type = "point", position = {1, 0, 0}},
            angle = {type = "isotropic"}, energy = 3}},
    },
})
local mixed = alea.sample_source(mixture, 1000, 17)
local photons = 0
for i, particle in ipairs(mixed.particle) do
    if particle == 1 then
        photons = photons + 1
        assert(mixed.position[i][1] == 1)
    end
    assert(mixed.weight[i] == 1)
end
assert(math.abs(photons / 1000 - 0.75) < 0.05)
local mixed_result = alea.transport_run(system, xsdir, {
    histories = 8, source = mixture,
    tallies = {{score = "track_length", particle = "all"}},
})
assert(mixed_result.leaked == 8)
local mesh = alea.source_prepare({
    space = {type = "cartesian_mesh", x_edges = {0, 1, 3},
             y_edges = {0, 1}, z_edges = {0, 1, 2},
             values = {{{1, 0}}, {{1, 1}}}, value_mode = "density"},
    angle = {type = "isotropic"}, energy = 14.1,
})
assert(math.abs(alea.source_integrated_emissivity(mesh) - 5) < 1e-12)
local mesh_points = alea.sample_source(mesh, 1000, 63).position
local mesh_outer = 0
for _, point in ipairs(mesh_points) do
    assert(not (point[1] < 1 and point[3] >= 1))
    if point[1] >= 1 then mesh_outer = mesh_outer + 1 end
end
assert(math.abs(mesh_outer / 1000 - 0.8) < 0.05)
local mesh_strength = alea.source_prepare({
    space = {type = "cartesian_mesh", x_edges = {0, 1, 3},
             y_edges = {0, 1}, z_edges = {0, 1, 2},
             values = {{{1, 0}}, {{1, 1}}}, value_mode = "strength"},
    angle = {type = "isotropic"}, energy = 14.1,
})
assert(math.abs(alea.source_integrated_emissivity(mesh_strength) - 3) < 1e-12)
assert(not pcall(alea.source_prepare, {
    space = {type = "cartesian_mesh", x_edges = {0, 1},
             y_edges = {0, 1}, z_edges = {0, 1, 2},
             values = {{{1}}}, value_mode = "density"},
    angle = {type = "isotropic"}, energy = 14.1,
}))
collectgarbage("collect")
local replay = alea.sample_source(prepared, 1, 17, 8)
assert(replay.direction[1][1] == preview.direction[3][1])
local prepared_result = alea.transport_run(system, xsdir, {
    histories = 4, seed = 17, history_offset = 6, source = prepared,
    tallies = {{score = "track_length"}},
})
assert(prepared_result.leaked == 4)

for _, space in ipairs({
    {type = "line", start = {0, 0, 0}, ["end"] = {2, 0, 0}},
    {type = "sphere", center = {0, 0, 0}, inner_radius = 0.5, outer_radius = 1},
    {type = "cylinder", base = {0, 0, 0}, axis = {0, 0, 2},
     inner_radius = 0.5, outer_radius = 1},
}) do
    local source = alea.source_prepare({
        space = space, angle = {type = "isotropic"}, energy = 14.1,
    })
    local samples = alea.sample_source(source, 32, 13)
    for _, point in ipairs(samples.position) do
        if space.type == "line" then
            assert(point[1] >= 0 and point[1] <= 2)
            assert(point[2] == 0 and point[3] == 0)
        elseif space.type == "sphere" then
            local radius = math.sqrt(point[1]^2 + point[2]^2 + point[3]^2)
            assert(radius >= 0.5 - 1e-12 and radius <= 1 + 1e-12)
        else
            local radius = math.sqrt(point[1]^2 + point[2]^2)
            assert(radius >= 0.5 - 1e-12 and radius <= 1 + 1e-12)
            assert(point[3] >= 0 and point[3] <= 2)
        end
    end
end

local torus = alea.source_prepare({
    space = {type = "torus", major_radius = 3, minor_radius = 1},
    angle = {type = "isotropic"}, energy = 14.1,
})
local torus_points = alea.sample_source(torus, 64, 13).position
assert(#torus_points == 64)
for _, point in ipairs(torus_points) do
    local radius = math.sqrt(point[1]^2 + point[2]^2)
    assert((radius - 3)^2 + point[3]^2 <= 1 + 1e-12)
end
for _, space in ipairs({
    {type = "torus", minor_radius = 1},
    {type = "torus", major_radius = 3},
    {type = "torus", major_radius = "invalid", minor_radius = 1},
    {type = "torus", major_radius = 3, minor_radius = false},
    {type = "torus", major_radius = 3, minor_radius = 0},
    {type = "torus", major_radius = 3, minor_radius = -1},
    {type = "torus", major_radius = 1, minor_radius = 1},
    {type = "torus", major_radius = 1, minor_radius = 3},
    {type = "torus", major_radius = math.huge, minor_radius = 1},
    {type = "torus", major_radius = 3, minor_radius = 0/0},
}) do
    assert(not pcall(alea.source_prepare, {
        space = space, angle = {type = "isotropic"}, energy = 14.1,
    }))
end

for _, particle in ipairs({"neutron", "photon"}) do
    local config = {
        histories = 4, seed = 7,
        source = {particle = particle, energy = 2,
                  space = {type = "point", position = {0, 0, 0}},
                  angle = {type = "monodirectional", direction = {1, 0, 0}}},
        tallies = {
            {score = "track_length", particle = particle},
            {score = "track_length", domain = "mesh", particle = particle,
             lower = {-2, -2, -2}, upper = {2, 2, 2},
             dimensions = {2, 1, 1}, energy_edges = {0, 3}},
        },
    }
    local result = alea.transport_run(system, xsdir, config)
    assert(result.histories == 4 and result.leaked == 4)
    assert(math.abs(result.tallies[1].mean[1] - 2) < 1e-10)
    assert(result.tallies[1].standard_error[1] == 0)
    assert(math.abs(result.tallies[2].mean[1]) < 1e-10)
    assert(math.abs(result.tallies[2].mean[2] - 2) < 1e-10)
    local replay = alea.transport_run(system, xsdir, config)
    assert(replay.tallies[1].sum[1] == result.tallies[1].sum[1])
end

local gapped = alea.load_mcnp_string([[Thin gap in a filled sphere
1 0 -3 fill=7
2 0 3 imp:n=0
11 0 -1 u=7
12 0 2 u=7

1 px 1
2 px 1.00000000005
3 so 3
]])
local gap_config = {source = {particle = "neutron", energy = 2,
    space = {type = "point", position = {0, 0, 0}},
    angle = {type = "monodirectional", direction = {1, 0, 0}}}}
local ok, err = pcall(alea.transport_run, gapped, xsdir, gap_config)
assert(not ok and err:match("transport failed"))
gap_config.navigation_validation = "transport"
local recovered = alea.transport_run(gapped, xsdir, gap_config)
assert(recovered.leaked == 1 and recovered.recovery.gaps == 1)
assert(math.abs(recovered.recovery.distance_cm - 5e-11) < 1e-16)

local box = alea.transport_run(system, xsdir, {
    histories = 8,
    source = {particle = "neutron", energy = 14.1,
              space = {type = "box", lower = {0, 0, 0}, upper = {0, 0, 0}},
              angle = {type = "isotropic"}},
    tallies = {{score = "track_length"}},
})
assert(box.leaked == 8)
local ok = pcall(function()
    alea.transport_run(system, xsdir, {
        source = {energy = 1,
                  space = {type = "point", position = {0, 0, 0}},
                  angle = {type = "monodirectional", direction = {1, 0, 0}}},
        tallies = {{score = "invalid"}},
    })
end)
assert(not ok)
