function metric = setMinkowski(gridSize)
%% SETMINKOWSKI: Builds metric terms for a flat Minkowski space
%
%   INPUTS:
%   gridSize - World size in [t,x,y,z]
%
%   OUTPUTS:
%   metric - Metric struct containing the metric tensor as a 4x4 cell of 4D arrays.

% Check input gridSize
if ~isvector(gridSize) || length(gridSize) ~= 4
    error("gridSize must be a 4-element vector [t, x, y, z].");
end

% Initialize metric struct
metric.type = "metric";
metric.coords = "cartesian";
metric.tensor = cell(4, 4);

% dt^2 term
metric.tensor{1,1} = -ones(gridSize);

% Non-time diagonal terms
metric.tensor{2,2} = ones(gridSize);
metric.tensor{3,3} = ones(gridSize);
metric.tensor{4,4} = ones(gridSize);

% Cross terms
crossTerms = [2, 1; 1, 2; 1, 3; 3, 1; 2, 3; 3, 2; 2, 4; 4, 2; 3, 4; 4, 3; 1, 4; 4, 1];
for i = 1:size(crossTerms, 1)
    metric.tensor{crossTerms(i, 1), crossTerms(i, 2)} = zeros(gridSize);
    metric.tensor{crossTerms(i, 2), crossTerms(i, 1)} = zeros(gridSize);
end

end
