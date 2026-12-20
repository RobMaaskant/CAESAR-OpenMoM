function Const = LoadConstants
% LoadConstants  Return free-space constants in SI units and default integration rules.

    % Material constants in vacuum
    Const.Mu0      = 1.2566370613 * 1E-06;
    Const.Epsilon0 = 8.8541878188 * 1E-12;
    Const.Eta0     = sqrt(Const.Mu0 / Const.Epsilon0);
    Const.c0       = sqrt(1 / (Const.Mu0 * Const.Epsilon0));

    % Distance limit, test order, source order and singular terms.
    % Use singularity subtraction for self interactions.
    Const.IntegPlanEFIE = [Inf, 7, 7, 3];
    Const.IntegPlanMFIE = Const.IntegPlanEFIE;
end
