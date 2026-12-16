function tests = testEnergyConditions
tests = functiontests(localfunctions);
end

function testRescaledPerfectFluid(testCase)
gridSize = [1, 2, 2, 2];
metric = metricGet_Minkowski(gridSize);
metric.tensor{1, 1}(:) = -0.5;
energy = metric;
energy.type = "Stress-Energy";
energy.tensor{1, 1}(:) = 0.5;
for i = 2:4
    metric.tensor{i, i}(:) = 1.5;
    energy.tensor{i, i}(:) = -0.3;
end

for condition = {"Null", "Weak"}
    map = getEnergyConditions(energy, metric, condition{1}, 4, 2);
    verifyEqual(testCase, map, 0.4 * ones(gridSize), 'AbsTol', 1e-12);
end
end
