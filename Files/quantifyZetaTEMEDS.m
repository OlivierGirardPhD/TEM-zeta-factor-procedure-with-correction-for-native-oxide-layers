function [C_wt_mat, t_nm_vec, dC_wt_mat, dt_nm_vec, convInfo] = quantifyZetaTEMEDS(rho_gcm3, I_cps_nA_mat, mu_over_rho_cm2_g, zeta_gcm2, dI_cps_nA_mat, dzeta_gcm2, alpha, beta, opts)
% QUANTIFYZETATEMEDS  TEM-EDS zeta-factor quantification for multiple points.
%
%   This function applies the zeta-factor method for TEM-EDS quantification
%   to estimate both (i) mass fractions and (ii) thin-foil thickness for
%   multiple analysis points. Each column of the intensity matrix is treated
%   as one independent analysis point.
%
%   Absorption is corrected iteratively using a Philibert-type absorption
%   factor. If uncertainties on intensities and zeta factors are provided,
%   uncertainties on composition and thickness are estimated by perturbing
%   one input variable at a time, following the error-propagation approach
%   described by Watanabe and Williams (2006), Eq. (19).
%
% INPUTS
%   rho_gcm3          Density of the specimen [g/cm^3], scalar.
%
%   I_cps_nA_mat      Net X-ray intensities [cps/nA], N x M matrix.
%                     Rows correspond to elements or X-ray lines.
%                     Columns correspond to analysis points.
%
%   mu_over_rho_cm2_g Mass absorption coefficient matrix [cm^2/g], N x N.
%                     Entry (j,i) is the absorption of X-ray line j by
%                     element i.
%
%   zeta_gcm2         Zeta factors [g/cm^2], N x 1 or 1 x N vector.
%                     These must be consistent with intensities expressed in
%                     cps/nA.
%
%   dI_cps_nA_mat     Optional 1-sigma uncertainties on intensities [cps/nA],
%                     N x M matrix. Use [] to skip uncertainty propagation.
%
%   dzeta_gcm2        Optional 1-sigma uncertainties on zeta factors [g/cm^2],
%                     N x 1 or 1 x N vector. Use [] to skip uncertainty
%                     propagation.
%
%   alpha             Detector/sample geometry angle [rad]. Default: 20 deg.
%
%   beta              Detector/sample geometry angle [rad]. Default: 70 deg.
%
%   opts              Optional structure with fields:
%                     maxIter              Maximum number of iterations (30).
%                     tolC                 Composition convergence tolerance (1e-6).
%                     tolRhoT              Mass-thickness convergence tolerance (1e-9).
%                     clampNegativePerturb Force perturbed intensities >= 0 (true).
%
% OUTPUTS
%   C_wt_mat          Mass fractions, N x M matrix. Each column sums to ~1
%                     when intensities are non-zero and convergence is reached.
%
%   t_nm_vec          Thickness values [nm], 1 x M vector.
%
%   dC_wt_mat         Uncertainties on mass fractions, N x M matrix. Returns
%                     [] when uncertainty propagation is not requested.
%
%   dt_nm_vec         Uncertainties on thickness values [nm], 1 x M vector.
%                     Returns [] when uncertainty propagation is not requested.
%
%   convInfo          2 x M matrix containing convergence information for the
%                     unperturbed solution:
%                     row 1: converged flag, 0 or 1;
%                     row 2: number of iterations.
%
% MODEL
%   A_j    = x_j / (1 - exp(-x_j))
%   x_j    = (mu/rho)_specimen,j * (rho*t) * geometry_factor
%   rho*t  = sum_j(zeta_j * I_j * A_j)
%   C_i    = (zeta_i * I_i * A_i) / sum_j(zeta_j * I_j * A_j)
%
% UNCERTAINTY PROPAGATION
%   dC_j = sqrt( sum_k[ C_j(zeta_k + dzeta_k) - C_j ]^2 ...
%              + sum_k[ C_j(I_k    + dI_k)    - C_j ]^2 )
%
%   dt   = sqrt( sum_k[ t(zeta_k + dzeta_k) - t ]^2 ...
%              + sum_k[ t(I_k    + dI_k)    - t ]^2 )
%
% MATLAB compatibility: tested for MATLAB R2018a syntax.

    if nargin < 7 || isempty(alpha), alpha = 20*pi()/180; end
    if nargin < 8 || isempty(beta),  beta  = (90-20)*pi()/180; end
    if nargin < 9 || isempty(opts),  opts  = struct(); end

    if ~isfield(opts,'maxIter'), opts.maxIter = 30; end
    if ~isfield(opts,'tolC'),    opts.tolC    = 1e-6; end
    if ~isfield(opts,'tolRhoT'), opts.tolRhoT = 1e-9; end
    if ~isfield(opts,'clampNegativePerturb'), opts.clampNegativePerturb = true; end

    haveErrI    = (nargin >= 5) && ~isempty(dI_cps_nA_mat);
    haveErrZeta = (nargin >= 6) && ~isempty(dzeta_gcm2);
    haveErr     = haveErrI || haveErrZeta;

    if haveErr && ~(haveErrI && haveErrZeta)
        error('Both dI_cps_nA_mat and dzeta_gcm2 must be provided to propagate uncertainties. Use [] for both to skip this step.');
    end

    % Validate input dimensions and basic physical constraints.
    assert(isscalar(rho_gcm3) && rho_gcm3 > 0, 'rho_gcm3 must be a scalar > 0.');
    assert(isnumeric(I_cps_nA_mat) && ndims(I_cps_nA_mat) == 2, 'I_cps_nA_mat must be a 2D numeric matrix.');
    assert(all(I_cps_nA_mat(:) >= 0), 'I_cps_nA_mat must contain non-negative net intensities.');

    [N, M] = size(I_cps_nA_mat);

    assert(all(size(mu_over_rho_cm2_g) == [N N]), 'mu_over_rho_cm2_g must be an N x N matrix.');

    % Convert zeta factors to the internal convention used by the original routine.
    % The numerical factor is kept unchanged to preserve backward compatibility.
    z = zeta_gcm2(:) / 6.2415E9;
    assert(numel(z) == N, 'zeta_gcm2 must contain N elements, where N is the number of rows in I_cps_nA_mat.');

    if haveErr
        assert(all(size(dI_cps_nA_mat) == [N M]), 'dI_cps_nA_mat must be an N x M matrix.');
        assert(all(dI_cps_nA_mat(:) >= 0), 'dI_cps_nA_mat must contain non-negative uncertainties.');

        dz = dzeta_gcm2(:) / 6.2415E9;
        assert(numel(dz) == N, 'dzeta_gcm2 must contain N elements.');
        assert(all(dz >= 0), 'dzeta_gcm2 must contain non-negative uncertainties.');
    else
        dz = [];
    end

    % Geometry factor used in the absorption correction. This expression is
    % preserved from the original implementation.
    geometry_factor = sin(beta) / cos(beta - alpha);

    if ~isfinite(geometry_factor) || geometry_factor <= 0
        error('Invalid alpha/beta geometry: the absorption geometry factor must be finite and > 0.');
    end

    % Preallocate outputs.
    C_wt_mat      = nan(N, M);
    t_nm_vec      = nan(1, M);
    converged_vec = false(1, M);
    it_vec        = zeros(1, M);

    if haveErr
        dC_wt_mat = nan(N, M);
        dt_nm_vec = nan(1, M);
    else
        dC_wt_mat = [];
        dt_nm_vec = [];
    end

    % Process each analysis point independently.
    for m = 1:M
        I = I_cps_nA_mat(:,m);

        % If all intensities are zero, the point cannot be quantified.
        if ~any(I > 0)
            converged_vec(m) = false;
            it_vec(m) = 0;
            continue;
        end

        % Compute the unperturbed solution.
        [C0, rhoT0, it0, conv0] = solveOneAnalysisPoint(I, z, mu_over_rho_cm2_g, geometry_factor, opts);

        C_wt_mat(:,m) = C0;
        t_nm_vec(1,m) = (rhoT0 ./ rho_gcm3) * 1e7; % Convert cm to nm.

        converged_vec(m) = conv0;
        it_vec(m)        = it0;

        % Propagate uncertainties only when the unperturbed solution is valid.
        if haveErr && conv0 && all(isfinite(C0)) && isfinite(rhoT0) && rhoT0 > 0
            dI = dI_cps_nA_mat(:,m);

            sumsq_C = zeros(N,1);
            sumsq_t = 0;
            t0 = t_nm_vec(1,m);

            % Contribution from zeta-factor uncertainties.
            for k = 1:N
                z_pert = z;
                z_pert(k) = z_pert(k) + dz(k);

                [Ck, rhoTk, ~, convk] = solveOneAnalysisPoint(I, z_pert, mu_over_rho_cm2_g, geometry_factor, opts);

                if convk && all(isfinite(Ck)) && isfinite(rhoTk) && rhoTk > 0
                    tk = (rhoTk ./ rho_gcm3) * 1e7;

                    dCk = Ck - C0;
                    sumsq_C = sumsq_C + dCk.^2;

                    dt = tk - t0;
                    sumsq_t = sumsq_t + dt^2;
                else
                    % If one perturbed solution fails, the propagated uncertainty
                    % for this analysis point is considered undefined.
                    sumsq_C(:) = NaN;
                    sumsq_t = NaN;
                    break;
                end
            end

            % Contribution from intensity uncertainties.
            if ~any(isnan(sumsq_C)) && ~isnan(sumsq_t)
                for k = 1:N
                    I_pert = I;
                    I_pert(k) = I_pert(k) + dI(k);

                    if opts.clampNegativePerturb && I_pert(k) < 0
                        I_pert(k) = 0;
                    end

                    [Ck, rhoTk, ~, convk] = solveOneAnalysisPoint(I_pert, z, mu_over_rho_cm2_g, geometry_factor, opts);

                    if convk && all(isfinite(Ck)) && isfinite(rhoTk) && rhoTk > 0
                        tk = (rhoTk ./ rho_gcm3) * 1e7;

                        dCk = Ck - C0;
                        sumsq_C = sumsq_C + dCk.^2;

                        dt = tk - t0;
                        sumsq_t = sumsq_t + dt^2;
                    else
                        sumsq_C(:) = NaN;
                        sumsq_t = NaN;
                        break;
                    end
                end
            end

            dC_wt_mat(:,m) = sqrt(sumsq_C);
            dt_nm_vec(1,m) = sqrt(sumsq_t);
        end
    end

    convInfo = [double(converged_vec(:))'; it_vec(:)'];
end

function [C, rhoT, it, converged] = solveOneAnalysisPoint(I, z, mu_over_rho_cm2_g, geometry_factor, opts)
%SOLVEONEANALYSISPOINT  Solve one zeta-factor quantification iteratively.
%
%   The initial estimate ignores absorption. Composition and mass-thickness
%   are then updated until both composition and mass-thickness converge.

    A = ones(size(I));
    S = z .* I .* A;
    rhoT = sum(S);

    if ~(rhoT > 0) || ~isfinite(rhoT)
        C = nan(numel(I),1);
        rhoT = nan;
        it = 0;
        converged = false;
        return;
    end

    C = S ./ rhoT;

    converged = false;
    it = 0;

    for it = 1:opts.maxIter
        % Specimen mass absorption coefficient for each quantified X-ray line.
        mu_sp = mu_over_rho_cm2_g * C; % [cm^2/g]

        % Dimensionless absorption parameter.
        x = mu_sp .* rhoT .* geometry_factor;

        % Philibert-type absorption correction factor.
        A_new = philibertAbsorptionFactor(x);

        % Update mass-thickness and composition using corrected intensities.
        S_new = z .* I .* A_new;
        rhoT_new = sum(S_new);

        if ~(rhoT_new > 0) || ~isfinite(rhoT_new)
            converged = false;
            C = nan(numel(I),1);
            rhoT = nan;
            return;
        end

        C_new = S_new ./ rhoT_new;

        dC = max(abs(C_new - C));
        dRhoT = abs(rhoT_new - rhoT);

        if dC < opts.tolC && dRhoT < opts.tolRhoT
            converged = true;
            C = C_new;
            rhoT = rhoT_new;
            break;
        end

        C = C_new;
        rhoT = rhoT_new;
    end
end

function A = philibertAbsorptionFactor(x)
%PHILIBERTABSORPTIONFACTOR  Compute A = x/(1 - exp(-x)) robustly.
%
%   A Taylor expansion is used for very small x to avoid numerical loss of
%   precision caused by cancellation in 1 - exp(-x).

    A = zeros(size(x));

    small = abs(x) < 1e-6;
    xs = x(small);
    A(small) = 1 + xs/2 + (xs.^2)/12;

    big = ~small;
    xb = x(big);
    A(big) = xb ./ (1 - exp(-xb));

    % Numerical fallback for unexpected non-finite values.
    A(~isfinite(A)) = 1;
end
