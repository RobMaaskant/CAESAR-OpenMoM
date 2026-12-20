function [Nodes, Tri, EqualNodes, ListOfEqualNodes, varargout] = ...
    TriRWGRenumberingForTouchingMeshes(Nodes, Tri, varargin)
% TriRWGRenumberingForTouchingMeshes  Merge shared vertices and remap triangle and optional RWG indices.

    Tol        = 1e12;
    NodesTemp  = round(Nodes(:, 1:3) * Tol) / Tol;
    [~, b, c]  = unique(NodesTemp, 'rows', 'stable'); % Find unique nodes
    c          = c.'; % Otherwise, for single triangle on next line the "Tri" is transposed
    Tri        = c(Tri); % Renumber tri, c indicates the positions of the unique list to form the old list
    [a1, ~, ~] = setxor(b, 1:size(Nodes, 1)); % Which nodes are not used to get a unique set?
    % b indicates the positions of the old list to create the new list

    NodesTemp        = round(Nodes(a1, :) * Tol) / Tol;
    ListOfEqualNodes = unique(NodesTemp, 'rows');
    Nodes            = Nodes(b, 1:3); % To get double precision back
    EqualNodes       = unique(c(a1)).';

    if nargin == 3
        RWG         = varargin{1};
        RWG(:, 1:4) = c(RWG(:, 1:4)); % Renumber RWG node indices
        varargout   = {RWG};
    end
end
