function PlotAverageSurfaceCurrent(Geom, Mesh, J, varargin)
% PlotAverageSurfaceCurrent  Plot the magnitude of the surface current in dB relative to 1 A/m.

    % Use a finite colour scale even for zero or spatially uniform currents.
    I     = 10 * log10(sum(abs(J).^2, 2));
    TxMax = max(I);
    TxMin = min(I);
    if TxMax == -Inf
        TxMax = 0;
    end
    if TxMin == -Inf || TxMin == TxMax
        TxMin = TxMax - 50;
    end

    if nargin == 4
        TitleText = varargin{1};
    elseif nargin == 5
        TitleText  = varargin{1};
        [~, Index] = min(I);
        I(Index)   = varargin{2};
    elseif nargin == 6
        TitleText = varargin{1};
        TxMin     = varargin{2};
        TxMax     = varargin{3};
    end

    Faces    = Mesh.tri;
    Vertices = Geom.Nodes;

    if TxMin >= TxMax
        error('The lower colour limit must be below the upper limit.');
    end
    FaceColor = max(TxMin, min(TxMax, I));
    figure;
    hold on;
    patch('Faces', Faces, 'Vertices', Vertices, 'FaceVertexCData', FaceColor, 'FaceColor', 'flat');
    view(3);
    daspect([1 1 1]);
    grid on;
    if nargin == 4 || nargin == 5 || nargin == 6
        title(TitleText, 'FontSize', 12, 'FontWeight', 'bold');
    else
        title('Surface current |J| [dB re 1 A/m]', 'FontSize', 12, 'FontWeight', 'bold');
    end
    set(gca, 'CLim', [TxMin TxMax]);
    h       = colorbar;
    h.Ticks = linspace(TxMin, TxMax, 6);
    set(h, 'FontSize', 12);
    set(h, 'FontWeight', 'bold');
    xlabel('x [m]', 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('y [m]', 'FontSize', 12, 'FontWeight', 'bold');
    zlabel('z [m]', 'FontSize', 12, 'FontWeight', 'bold');
    set(gca, 'FontSize', 12);
    set(gca, 'FontWeight', 'bold');
end
