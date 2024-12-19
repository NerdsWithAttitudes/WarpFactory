function plotTensor(tensor, alpha, slicedPlanes, sliceLocations)

% PLOTTENSOR: Plots the unique elements of the tensor based on the slice plane
%
%   INPUTS:
%   tensor - Tensor struct object either metric or stress-energy.
%
%   alpha - Alpha value of the surface grid display from 0 to 1, double type.
%   Default is 0.2.
%
%   slicedPlanes - Coordinates that are sliced [coords1, coords2], index values from 1 to 4, double type.
%   Default is [1, 4] (X-Y plane).
%
%   sliceLocations - Location of the slice in [coords1, coords2], double type.
%   Default is the center of the tensor dimensions.
%
%   OUTPUTS:
%   [none]

% Handle default input arguments
if nargin < 2
    alpha = 0.2;
end
if nargin < 3
    slicedPlanes = [1, 4]; % Assume X,Y plane
end
if nargin < 4
    s = size(tensor.tensor{1, 1});
    sliceLocations = round((s+1)./2); % Assume center
end

% Verify tensor
if ~verifyTensor(tensor)
    error("Tensor is not verified. Please verify tensor using verifyTensor(tensor).")
end

% Check that the sliced planes are different
if slicedPlanes(1) == slicedPlanes(2)
    error("Selected planes must not be the same. Select two different planes to slice along.")
end

% Round sliceLocations
sliceLocations = round(sliceLocations);

% Check that the sliceLocations are inside the world
if any(sliceLocations < 1) || any(sliceLocations > size(tensor.tensor{1, 1}, slicedPlanes))
    error('sliceLocations are outside the tensor dimensions.')
end

% Determine tensor type and index for title
titleCharacter = switch lower(tensor.type)
    case "metric"
        "g"
    case "stress-energy"
        "T"
    otherwise
        error("Unknown tensor type. Must be 'Metric' or 'Stress-Energy'.")
end;

titleAugment1 = "";
titleAugment2 = "";
switch lower(tensor.index)
    case "covariant"
        titleAugment1 = "_{";
        titleAugment2 = "}";
    case "contravariant"
        titleAugment1 = "^{";
        titleAugment2 = "}";
    case "mixedupdown"
        titleAugment1 = "^{";
        titleAugment2 = "}_{";
    case "mixeddownup"
        titleAugment1 = "_{";
        titleAugment2 = "}^{";
    otherwise
        error("Unknown tensor index. Must be 'covariant', 'contravariant', 'mixedupdown', or 'mixeddownup'.")
end

% Check that the coords are cartesian
if strcmpi(tensor.coords, "cartesian")
    [xLabelText, yLabelText] = labelCartesianAxis(slicedPlanes);
    
    % Determine coordinates to plot
    c1 = [1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4];
    c2 = [1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4];
    
    % Get slice data
    idx = getSliceData(slicedPlanes, sliceLocations, tensor);
    
    % Plot each component
    for i = 1:length(c1)
        component = squeeze(tensor.tensor{c1(i), c2(i)}(idx{1}, idx{2}, idx{3}, idx{4}));
        plotComponent(component', ...
            [titleCharacter, titleAugment1, num2str(c1(i)), titleAugment2, num2str(c2(i)), "}"], ...
            xLabelText, yLabelText, alpha);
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
function verified = verifyTensor(tensor)
    % Implement actual verification logic here
    verified = true;
end

% Placeholder for getSliceData function
function idx = getSliceData(slicedPlanes, sliceLocations, tensor)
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
