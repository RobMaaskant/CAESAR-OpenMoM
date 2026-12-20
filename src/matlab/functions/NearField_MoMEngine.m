function Field = ...
    NearField_MoMEngine(Const, Geom, Mesh, RWG_Index, RWG_Coef, SourceTypeIn, rObserv, FieldTypeOut, FreqCount, k)
% NearField_MoMEngine  Evaluate E, H or both at Cartesian observation points.

    % 25-Aug-2025 Rob Maaskant, Chalmers
    %
    % RWG_Index    = Index array of source RWGs
    % RWG_Coef     = Complex amplitudes of RWGs describing the source current distribution
    % SourceTypeIn = 'J' for electric surface currents
    % rObserv      = [x1 y1 z1; x2 y2 z2; ...] Mx3 matrix with M observation points
    % FieldTypeOut = 'E', 'H', or 'EH'
    %
    % FreqCount selects the frequency when k is a vector.

    validateattributes(rObserv, {'double'}, {'real', 'finite', 'nonempty', '2d', 'ncols', 3});
    validateattributes(FreqCount, {'numeric'}, {'scalar', 'integer', 'positive', '<=', numel(Const.Freq)});
    % The three observation RWGs integrate to L^2/6 along x, y and z.
    if ~strcmp(SourceTypeIn, 'J')
        error('This distribution supports electric surface currents (J) only.');
    end
    if ~any(strcmp(FieldTypeOut, {'E', 'H', 'EH'}))
        error('Request E, H or EH.');
    end
    if ~isscalar(k)
        k = k(FreqCount);
    end
    if ~isfinite(k) || k == 0
        error('The wavenumber must be finite and nonzero.');
    end
    if ~isempty(RWG_Coef)
        validateattributes(RWG_Index, {'numeric'}, ...
                           {'vector', 'integer', 'positive', '<=', size(Mesh.RWG, 1)});
    end
    RWG_Coef = RWG_Coef(:);
    if ~isempty(RWG_Coef) && numel(RWG_Coef) ~= numel(RWG_Index)
        error('Specify one current coefficient per source RWG.');
    end
    L = 2 * pi / abs(k) / 1e6;
    [MeshNearField, GeomNearField] = GenerateNearFieldMesh(rObserv, L);
    SourceRWGs = RWG_Index;
    ObservationRWGs = (1:size(MeshNearField.RWG, 1)) + size(Mesh.RWG, 1);
    [Mesh, Geom] = CombineDisjointMeshes(Mesh, Geom, MeshNearField, GeomNearField);

    Nodes            = Geom.Nodes.';
    Tris             = uint32(Mesh.tri - 1).';
    Tri_rc           = Mesh.rc.';
    Areas            = Mesh.A.';
    RWGs             = uint32(Mesh.RWG - 1).';
    RWG_l            = Mesh.l.';
    Normals          = Mesh.Normal.';
    k                = complex(k);
    eta              = complex(Const.Eta0);
    SourceRWGsC      = uint32(SourceRWGs - 1).';
    ObservationRWGsC = uint32(ObservationRWGs - 1).';

    %%
    % The observation mesh stores all x probes, then all y and z probes.
    if any(strcmp(FieldTypeOut, {'E', 'EH'}))
        Field.E = [];
        if ~isempty(RWG_Coef)
            ZBlock = fm_EJ_fn(Nodes, Tris, Tri_rc, Normals, Areas, RWGs, RWG_l, ...
                              SourceRWGsC, ObservationRWGsC, k, eta, Const.IntegPlanEFIE);
            Field.E = reshape(6 * (ZBlock * RWG_Coef) / L^2, [], 3);
        end
    end

    if any(strcmp(FieldTypeOut, {'H', 'EH'}))
        Field.H = [];
        if ~isempty(RWG_Coef)
            ZBlock = fm_HJ_fn(Nodes, Tris, Tri_rc, Normals, Areas, RWGs, RWG_l, ...
                              SourceRWGsC, ObservationRWGsC, k, Const.IntegPlanMFIE);
            Field.H = reshape(6 * (ZBlock * RWG_Coef) / L^2, [], 3);
        end
    end

    Field.X            = rObserv(:, 1);
    Field.Y            = rObserv(:, 2);
    Field.Z            = rObserv(:, 3);
    Field.Polarization = 'rectangular';
    Field.StorageType  = 'rectangular';
    Field.NearFar      = 'near';
    Field.Freq         = Const.Freq(FreqCount);
end
