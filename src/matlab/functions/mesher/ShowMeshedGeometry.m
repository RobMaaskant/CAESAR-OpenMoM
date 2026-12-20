function ShowMeshedGeometry(Const, Geom, Mesh, varargin)
% ShowMeshedGeometry  Plot the mesh and highlight the positive and negative feed triangles.

    RWG          = Mesh.RWG;
    RWGPortIndex = Mesh.Ports.VoltageGap.RWGPortIndex;
    Faces        = Mesh.tri;
    Vertices     = Geom.Nodes;

    NumberOfDeltaGaps = length(RWGPortIndex);

    if nargin == 3
        FaceColor = repmat([0 1 0], size(Faces, 1), 1); % Metal is green
    else
        if size(Faces, 1) > size(varargin{1}, 1)
            FaceColor = repmat(varargin{1}, size(Faces, 1), 1); % Metal has user defined color
        else
            FaceColor = varargin{1};
        end
    end

    if NumberOfDeltaGaps
        triPorts = [RWG(RWGPortIndex.', 5) RWG(RWGPortIndex.', 6)];
        FaceColor(triPorts(:, 2), :) = repmat([1 0 0], size(triPorts, 1), 1);
        FaceColor(triPorts(:, 1), :) = repmat([0 0 1], size(triPorts, 1), 1);
    end

    patch('Faces', Faces, 'Vertices', Vertices, 'FaceVertexCData', FaceColor, 'FaceColor', 'flat');

    title('Geometry', 'FontSize', 12, 'FontWeight', 'bold');
    if ~isempty(Geom.Ports.VoltageGap.Pos)
        Pos    = Geom.Ports.VoltageGap.Pos;
        Labels = num2str((1:size(Pos, 1)).');
        text(Pos(:, 1), Pos(:, 2), Pos(:, 3), Labels, 'FontSize', 12, 'FontWeight', 'bold');
    end

    view(3);
    grid on;
    xlabel('x [m]', 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('y [m]', 'FontSize', 12, 'FontWeight', 'bold');
    zlabel('z [m]', 'FontSize', 12, 'FontWeight', 'bold');
    set(gca, 'FontSize', 12);
    set(gca, 'FontWeight', 'bold');
    daspect([1 1 1]);
end
