function plotThreePlusOne(metric, slicedPlanes, sliceLocations, alpha)

% PLOTTHREEPLUSONE: Plots the 3+1 elements of the METRIC tensor based on the slice plane
%
%   INPUTS:
%   metric - Metric tensor struct object.
%
%   slicedPlanes - Coordinates that are sliced [coords1, coords2], index values from 1 to 4, double type.
%   Default is [1, 4] (X-Y plane).
%
%   sliceLocations - Location of the slice in [coords1, coords2], double type.
%   Default is the center of the metric dimensions.
%
%   alpha - Alpha value of the surface grid display from 0 to 1, double type.
%   Default is 0.2.
%
%   OUTPUTS:
%   [none]

% Handle default input arguments
if nargin < 2
    slicedPlanes = [1, 4]; % Assume X,Y plane
end
if nargin < 3
    s = size(metric.tensor{1, 1});
    sliceLocations = round((s+1)./2); % Assume center
end
if nargin < 4
    alpha = 0.2;
end

% Check that tensor is a metric
if ~strcmpi(metric.type, "metric")
    error("Must provide a metric object.");
end

% Verify tensor
if ~verifyTensor(metric)
    error("Metric is not verified. Please verify metric using verifyTensor(metric).")
end

% Check that the sliced planes are different
if slicedPlanes(1) == slicedPlanes(2)
    error("Selected planes must not be the same. Select two different planes to slice along.")
end

% Round sliceLocations
sliceLocations = round(sliceLocations);

% Check that the sliceLocations are inside the world
if any(sliceLocations < 1) || any(sliceLocations > size(metric.tensor{1,1}, slicedPlanes))
    error('sliceLocations are outside the metric dimensions.')
end

% Check that the coords are cartesian
if strcmpi(metric.coords, "cartesian")
    [alpha_lapse, betaDown, gammaDown, ~, ~] = threePlusOneDecomposer(metric);

    [xLabelText, yLabelText] = labelCartesianAxis(slicedPlanes);
    idx = getSliceData(slicedPlanes, sliceLocations, metric);

    % Plot alpha
    titleText = "\alpha";
    plotComponent(squeeze(alpha_lapse(idx{1}, idx{2}, idx{3}, idx{4}))', titleText, xLabelText, yLabelText, alpha);

    % Plot beta
    for i = 1:3
        titleText = "\beta_" + num2str(i);
        plotComponent(squeeze(betaDown{i}(idx{1}, idx{2}, idx{3}, idx{4}))', titleText, xLabelText, yLabelText, alpha);
    end

    % Plot gamma
    c = [1, 1; 1, 2; 1, 3; 2, 2; 2, 3; 3, 3];

    for i = 1:size(c, 1)
        titleText = "\gamma_{" + num2str(c(i, 1)) + num2str(c(i, 2)) + "}";
        plotComponent(squeeze(gammaDown{c(i, 1), c(i, 2)}(idx{1}, idx{2}, idx{3}, idx{4}))', titleText, xLabelText, yLabelText, alpha);
    end

else
    error('Unknown coordinate system. Must be: "cartesian"')
end

end

% Helper function to label Cartesian axes
function [xLabelText, yLabelText] = labelCartesianAxis(slicedPlanes)
    axisLabels = ["x", "y", "z", "t"];
    xLabelText = axisLabels(slicedPlanes(1));
    yLabelText = axisLabels(slicedPlanes(2));
end

% Placeholder for verifyTensor function
function verified = verifyTensor(metric)
    % Implement actual verification logic here
    verified = true;
end

% Placeholder for threePlusOneDecomposer function
function [alpha_lapse, betaDown, gammaDown, ~, ~] = threePlusOneDecomposer(metric)
    % Implement actual decomposition logic here
    alpha_lapse = ones(size(metric.tensor{1,1})); % Example
    betaDown = {ones(size(metric.tensor{1,1})), ones(size(metric.tensor{1,1})), ones(size(metric.tensor{1,1}))};
    gammaDown = {ones(size(metric.tensor{1,1})), ones(size(metric.tensor{1,1})), ones(size(metric.tensor{1,1})), ...
                 ones(size(metric.tensor{1,1})), ones(size(metric.tensor{1,1})), ones(size(metric.tensor{1,1}))};
end

% Placeholder for getSliceData function
function idx = getSliceData(slicedPlanes, sliceLocations, metric)
    % Implement actual slice data extraction logic here
    idx = {sliceLocations(1), sliceLocations(2), :, :]; % Example
end

% Placeholder for plotComponent function
function plotComponent(component, title, xLabelText, yLabelText, alpha)
    % Implement actual plotting logic here
    figure;
    surf(component, 'FaceAlpha', alpha);
    title(title);
    xlabel(xLabelText);
    ylabel(yLabelText);
end
