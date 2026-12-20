function Array = AnalyzeUnitCellArrayStructureAndSymmetry(UnitCell)
% AnalyzeUnitCellArrayStructureAndSymmetry  Group translated unit cells and identify equivalent interactions.

    NumberOfUnitCellTypes = numel(UnitCell);
    Polygons              = [];
    UnitCellPositions     = [];
    UnitCellType          = [];
    PolygonCounter        = 0;

    for n = 1:NumberOfUnitCellTypes
        NumberOfUnitCellPolygons = size(UnitCell(n).Polygons, 1);
        for m = 1:size(UnitCell(n).ArrayPositions, 1)
            UnitCellType      = [UnitCellType n];
            UnitCellPositions = [UnitCellPositions; UnitCell(n).ArrayPositions(m, :)];
            if NumberOfUnitCellPolygons % Else unit cell mesh is assumed to be already known (e.g. CST imported)
                Polygons = [Polygons; ...
                          UnitCell(n).Polygons(:, 1) + UnitCell(n).ArrayPositions(m, 1) ...
                          UnitCell(n).Polygons(:, 2) + UnitCell(n).ArrayPositions(m, 2) ...
                          UnitCell(n).Polygons(:, 3) + UnitCell(n).ArrayPositions(m, 3) ...
                          UnitCell(n).Polygons(:, 4) + PolygonCounter ...
                          repmat(n, NumberOfUnitCellPolygons, 1) repmat(size(UnitCellPositions, 1), NumberOfUnitCellPolygons, 1)];
                PolygonCounter = Polygons(end, 4);
            end
        end
    end

    TotalNumberOfUnitCells = size(UnitCellPositions, 1);
    if TotalNumberOfUnitCells == 0
        error('At least one unit cell position is required.');
    end
    NeighboringUnitCells     = (1:TotalNumberOfUnitCells).';
    NeighboringUnitCellTypes = UnitCellType.';

    EqualUnitCells = [];
    Count          = 1;
    for n = 1:TotalNumberOfUnitCells
        if sum(sum(EqualUnitCells == n)) == 0
            Equal                = [];
            Index                = NeighboringUnitCells(n, :) ~= 0;
            RefUnitCellPositions = UnitCellPositions(NeighboringUnitCells(n, Index), :);
            RefUnitCellPositions = [RefUnitCellPositions(:, 1) - RefUnitCellPositions(1, 1) ...
                                  RefUnitCellPositions(:, 2) - RefUnitCellPositions(1, 2) ...
                                  RefUnitCellPositions(:, 3) - RefUnitCellPositions(1, 3)];
            RefUnitCells       = [RefUnitCellPositions NeighboringUnitCellTypes(n, 1:size(RefUnitCellPositions, 1)).'];
            Temp               = sum(NeighboringUnitCellTypes == repmat(NeighboringUnitCellTypes(n, :), TotalNumberOfUnitCells, 1), 2);
            UnitCellsUnderTest = find(Temp == size(NeighboringUnitCellTypes, 2));
            for m = 1:length(UnitCellsUnderTest)
                if UnitCellsUnderTest(m) ~= n
                    Index             = NeighboringUnitCells(UnitCellsUnderTest(m), :) ~= 0;
                    UnitCellUnderTest = UnitCellPositions(NeighboringUnitCells(UnitCellsUnderTest(m), Index), :);
                    UnitCellUnderTest = [UnitCellUnderTest(:, 1) - UnitCellUnderTest(1, 1) ...
                                       UnitCellUnderTest(:, 2) - UnitCellUnderTest(1, 2) ...
                                       UnitCellUnderTest(:, 3) - UnitCellUnderTest(1, 3)];
                    UnitCellUnderTest = [UnitCellUnderTest ...
                                       NeighboringUnitCellTypes(UnitCellsUnderTest(m), 1:size(UnitCellUnderTest, 1)).'];
                    Index     = ismember(single(UnitCellUnderTest), single(RefUnitCells), 'rows');
                    ZeroIndex = find(Index == 0);
                    if ~isempty(ZeroIndex)
                        for p = 1:length(ZeroIndex)
                            DiffVec = [UnitCellUnderTest(ZeroIndex(p), 1) - RefUnitCells(:, 1) ...
                                     UnitCellUnderTest(ZeroIndex(p), 2) - RefUnitCells(:, 2) ...
                                     UnitCellUnderTest(ZeroIndex(p), 3) - RefUnitCells(:, 3) ...
                                     UnitCellUnderTest(ZeroIndex(p), 4) - RefUnitCells(:, 4)];
                            Index2 = find((DiffVec(:, 1).^2 + DiffVec(:, 2).^2 + ...
                                         DiffVec(:, 3).^2 + DiffVec(:, 4).^2) < 1e-20);
                            if ismember(ZeroIndex(p), Index2)
                                Index(ZeroIndex(p)) = 1;
                            end
                        end
                    end
                    if isempty(find(Index == 0, 1))
                        Equal = [Equal UnitCellsUnderTest(m)];
                    end
                end
            end
            if length(Equal) >= 1
                EqualUnitCells(Count, 1:length(Equal) + 1) = [n Equal];
                Count = Count + 1;
            end
        end
    end
    CBFUnitCells = setxor(1:TotalNumberOfUnitCells, unique(EqualUnitCells(:, 2:end)));
    CBFUnitCells(CBFUnitCells == 0) = [];

    for n = 1:length(CBFUnitCells)
        [Row, ~] = find(EqualUnitCells == CBFUnitCells(n));
        if ~isempty(Row)
            EquivCBFUnitCells = EqualUnitCells(Row, EqualUnitCells(Row, :) ~= 0);
            EquivCBFUnitCellPos = UnitCellPositions(EquivCBFUnitCells, :);
            CenterPos = sum(EquivCBFUnitCellPos, 1) / length(EquivCBFUnitCells);
            DiffVec = EquivCBFUnitCellPos - CenterPos;
            [~, Index] = min(DiffVec(:, 1).^2 + DiffVec(:, 2).^2 + DiffVec(:, 3).^2);
            CBFUnitCells(n) = EquivCBFUnitCells(Index); % CBFUnitCell becomes most central lying CBFUnitCell
            [Row, Column] = find(EqualUnitCells == CBFUnitCells(n));
            Temp = EqualUnitCells(Row, 1);
            EqualUnitCells(Row, 1) = CBFUnitCells(n);
            EqualUnitCells(Row, Column) = Temp;
        end
    end

    PosDiffMatrix = zeros(TotalNumberOfUnitCells, TotalNumberOfUnitCells, 5);
    for dim = 1:3
        PosDiffMatrix(:, :, dim) = UnitCellPositions(:, dim) - UnitCellPositions(:, dim).';
    end
    Index = (1:TotalNumberOfUnitCells).';
    for n = 1:size(EqualUnitCells, 1)
        Index2 = EqualUnitCells(n, :) ~= 0;
        Index(EqualUnitCells(n, Index2)) = EqualUnitCells(n, 1);
    end
    PosDiffMatrix(:, :, 4) = repmat(Index, 1, TotalNumberOfUnitCells);
    PosDiffMatrix(:, :, 5) = repmat(Index.', TotalNumberOfUnitCells, 1);
    PosDiffMatrix = reshape(PosDiffMatrix, TotalNumberOfUnitCells * TotalNumberOfUnitCells, 5);
    [~, ~, Index2] = unique(single(PosDiffMatrix), 'rows');
    ZMoMSymmetryMatrix = triu(reshape(Index2, TotalNumberOfUnitCells, TotalNumberOfUnitCells));
    UnitCells = unique(ZMoMSymmetryMatrix);
    Index = 1:max(UnitCells);
    Index(UnitCells(2:end)) = 1:length(UnitCells) - 1;
    Index2 = find(ZMoMSymmetryMatrix ~= 0);
    ZMoMSymmetryMatrix(Index2) = Index(ZMoMSymmetryMatrix(Index2));

    Array.NeighboringUnitCellTypes = NeighboringUnitCellTypes;
    Array.NeighboringUnitCells = NeighboringUnitCells;
    Array.Polygons = Polygons;
    Array.EqualUnitCells = EqualUnitCells;
    Array.UnitCellPositions = UnitCellPositions;
    Array.CBFUnitCells = CBFUnitCells;
    Array.ZMoMSymmetryMatrix = ZMoMSymmetryMatrix;
end
