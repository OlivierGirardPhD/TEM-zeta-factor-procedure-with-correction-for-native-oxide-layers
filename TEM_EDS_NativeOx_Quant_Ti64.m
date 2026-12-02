%% TEM_EDS_NativeOx_Quant_Ti64
% TEM-EDS quantification of a Ti-6Al-4V thin foil with native oxide correction.
%
% Each row of the input dataset represents one TEM-EDS analysis. The script
% applies both standard zeta-factor quantification and a native-oxide-corrected
% quantification to the complete set of analyses.
%
% During the oxide correction, the matrix composition and thickness are
% recalculated iteratively. The mass absorption coefficients of the Ti-6Al-4V
% matrix are then evaluated separately for each analysis from its converged
% composition.
%
% Analyses listed in excludedIdx are omitted from the oxygen-signal fit and
% from the final concentration statistics.
%
% The script displays:
%
%   - The detected O K_alpha intensity as a function of Ti-6Al-4V thickness,
%     together with the fitted analytical oxide model.
%   - Concentration results for O, Al, Ti, V, and Fe.
%   - Tables of mean concentrations and two-sigma dispersions for the
%     retained analyses.
%   - A table of the relative 95% Student errors on the mean for both the
%     standard and oxide-corrected concentrations.
%
% Required files:
%
%   - Data/data_TEM_Core.mat
%   - Files/quantifyZetaTEMEDS.m
%
% Concentrations are expressed in wt%. The script is compatible with
% MATLAB R2018a.

clc;
clearvars;
close all;

%% Initialization

plotCfg = getFigureSettings_LMCore();

scriptDir = fileparts(mfilename('fullpath'));
filesDir  = fullfile(scriptDir, 'Files');
dataFile  = fullfile(scriptDir, 'Data', 'data_TEM_Core.mat');

addpath(filesDir);
load(dataFile);

Rose_crit = logical(Rose_crit(:));

nAnalyses = numel(I_OK);

if any([numel(I_AlK), numel(I_TiK), numel(I_VK), ...
        numel(I_FeK), numel(Rose_crit)] ~= nAnalyses)
    error('All intensity vectors and Rose_crit must contain the same number of analyses.');
end

%% Experimental and material parameters

% Detector and specimen geometry, in radians.
alpha = 20*pi()/180;
Tx    = 20*pi()/180;
beta  = 90*pi()/180 - Tx;

% ASTM Grade 23 composition limits shown in the concentration figures.
% Element order: O, Al, Ti, V, Fe.
grade23Center_wt = [0.065  6.00  89.81  4.00  0.125];
grade23HalfRange_wt = [0.065  0.50   0.72  0.50  0.125];
grade23Max_wt = grade23Center_wt + grade23HalfRange_wt;
grade23Min_wt = grade23Center_wt - grade23HalfRange_wt;

% Ti-6Al-4V matrix density.
rho_Ti64 = 4.43; % g/cm^3

% Zeta factors and their uncertainties for O, Al, Ti, V, and Fe, in g/cm^2.
zeta = [60.411 61.252 76.797 79.937 87.349 ]*0.1;% 
dzeta = [0.998 0.233 1.97 0.97 2.39] * 0.1;



% Mass absorption coefficients, in cm^2/g.
% Rows: emitted O K_alpha, Al K_alpha, Ti K_alpha, V K_alpha, Fe K_alpha.
% Columns: absorbing O, Al, Ti, V, Fe.
massAbsCoeff = [ ...
    1181, 6159, 22693, 24847, 3974; ...
    1590, 397.5, 2200.0, 2472.0, 3626.0; ...
    63.9, 263.8, 107.7, 122.5, 187.7; ...
    48.3, 202.4, 83.1, 94.6, 145.0; ...
    22.3, 96.5, 369.9, 403.4, 71.1 ...
    ];

% Composition, density, and thickness of the native oxide layers.
% One oxide layer is included on each side of the Ti-6Al-4V foil.
rho_oxide = 3.8978; % g/cm^3
C_oxide = [40.3428 4.2541 52.6852 2.7180 0] / 100;
C_oxide = C_oxide / sum(C_oxide);
oxideThickness_nm = 4.62;
dOxideThickness_nm = 2 * 0.43;

% Acquisition conditions used to calculate counting-statistics uncertainties.
probeCurrent_nA = 0.16;
liveTime_s = 20;

%% EDS intensities and uncertainties

% Set negative Fe intensities to zero before calculating their uncertainties.
I_FeK(I_FeK < 0) = 0;

% Counting-statistics uncertainties in cps/nA, reported as two sigma.
dI_OK  = 2 * sqrt(I_OK  * liveTime_s * probeCurrent_nA) / probeCurrent_nA / liveTime_s;
dI_AlK = 2 * sqrt(I_AlK * liveTime_s * probeCurrent_nA) / probeCurrent_nA / liveTime_s;
dI_TiK = 2 * sqrt(I_TiK * liveTime_s * probeCurrent_nA) / probeCurrent_nA / liveTime_s;
dI_VK  = 2 * sqrt(I_VK  * liveTime_s * probeCurrent_nA) / probeCurrent_nA / liveTime_s;
dI_FeK = 2 * sqrt(I_FeK * liveTime_s * probeCurrent_nA) / probeCurrent_nA / liveTime_s;

% Apply the Rose-criterion mask to the Fe intensities.
I_FeK = I_FeK .* double(Rose_crit);

% Assemble the intensity and uncertainty matrices used for quantification.
I_all = [ ...
    I_OK.'; ...
    I_AlK.'; ...
    I_TiK.'; ...
    I_VK.'; ...
    I_FeK.'];

dI_all = [ ...
    dI_OK.'; ...
    dI_AlK.'; ...
    dI_TiK.'; ...
    dI_VK.'; ...
    dI_FeK.'];

%% Excluded analyses

% Row indices of analyses omitted from the fit and concentration statistics.
excludedIdx = [20 40 41 53];

if any(excludedIdx < 1) || any(excludedIdx > nAnalyses)
    error('At least one excluded index is outside the dataset range.');
end

retainedMask = true(nAnalyses, 1);
retainedMask(excludedIdx) = false;
retainedIdx = find(retainedMask);

%% Standard zeta-factor quantification

[C_standard, ~, ~, ~, ~] = quantifyZetaTEMEDS( ...
    rho_Ti64, I_all, massAbsCoeff, zeta, dI_all, dzeta, alpha, beta);

C_standard_wt = C_standard * 100;
C_standardRetained_wt = C_standard_wt(:, retainedIdx);

%% Iterative native-oxide-corrected quantification

optsCorr.nIterMax = 30;
optsCorr.tol = 1e-8;
optsCorr.clampNegativeIcorr = true;

optsZeta.maxIter = 30;
optsZeta.tolC = 1e-6;
optsZeta.tolRhoT = 1e-9;
optsZeta.clampNegativePerturb = true;

[C_oxideCorrected, ~, thickness_Ti64_nm, ~, ~] = ...
    quantifyWithNativeOxideCorrection( ...
    rho_Ti64, I_all, dI_all, massAbsCoeff, zeta, dzeta, alpha, beta, ...
    oxideThickness_nm, dOxideThickness_nm, rho_oxide, C_oxide, ...
    optsCorr, optsZeta);

C_oxideCorrected = normalizeCompositionColumns(C_oxideCorrected);
thickness_Ti64_nm = thickness_Ti64_nm(:);

% Calculate the matrix absorption coefficients point by point from the
% converged composition of each analysis.
muLine_Ti64_byPoint = massAbsCoeff * C_oxideCorrected;
muO_Ti64_byPoint = muLine_Ti64_byPoint(1,:).';

%% Analytical oxygen model

% Calculate the effective oxide absorption coefficient for each X-ray line.
muLine_oxide = massAbsCoeff * C_oxide(:);

oxygenModels = calcIntensityModels( ...
    C_oxide(1), muLine_oxide(1), ...
    rho_oxide, rho_Ti64, zeta(1), oxideThickness_nm, alpha, beta);

oxygenConcentrationModel = calcConcentrationModel( ...
    I_OK, C_oxide(1), muLine_oxide(1), muO_Ti64_byPoint, ...
    rho_oxide, rho_Ti64, zeta(1), dzeta(1), ...
    oxideThickness_nm, dOxideThickness_nm, ...
    thickness_Ti64_nm, alpha, beta);

CO_Ti64_byPoint_wt = oxygenConcentrationModel.C_vol_calc( ...
    I_OK, thickness_Ti64_nm) * 100;

% Use the analytical oxide model to determine the oxygen concentration in
% the final oxide-corrected results.
C_oxideCorrected_wt = C_oxideCorrected * 100;
C_oxideCorrected_wt(1,:) = CO_Ti64_byPoint_wt.';
C_oxideCorrectedRetained_wt = C_oxideCorrected_wt(:, retainedIdx);

CO_Ti64_retained_wt = CO_Ti64_byPoint_wt(retainedIdx);
CO_Ti64_mean_wt = mean(CO_Ti64_retained_wt);
dCO_Ti64_2sigma_wt = 2 * std(CO_Ti64_retained_wt, 0);

%% Oxygen signal fit

% Fit the retained O K_alpha intensities using the thickness and matrix
% absorption coefficient calculated for each analysis.
thicknessFit_nm = thickness_Ti64_nm(retainedIdx);
muO_Ti64_fit = muO_Ti64_byPoint(retainedIdx);
I_OK_fit = I_OK(retainedIdx);

oxygenFitType = fittype(oxygenModels.I_em_fixedOxideThickness, ...
    'independent', {'t_matrix', 'mu_matrix'}, ...
    'coefficients', 'C_matrix');

fitOxygen = fit([thicknessFit_nm, muO_Ti64_fit], I_OK_fit, oxygenFitType, ...
    'StartPoint', 0, ...
    'Lower', 0, ...
    'Upper', 0.02);

fitParams = coeffvalues(fitOxygen);
fitCI = confint(fitOxygen);
CO_Ti64_fit = fitParams(1);
dCO_Ti64_fit = fitCI(2,1) - CO_Ti64_fit;

fprintf('\n\nThe oxide layer thickness is %4.2f +/- %4.2f nm.\n\n', ...
    oxideThickness_nm, dOxideThickness_nm);

fprintf('\nThe oxygen concentration in the Ti-6Al-4V matrix from the fit is %4.2f +/- %4.2f wt%%.\n\n', ...
    CO_Ti64_fit*100, dCO_Ti64_fit*100);

fprintf('\nThe mean oxygen concentration from the retained analyses is %4.2f +/- %4.2f wt%%, 2 sigma.\n\n', ...
    CO_Ti64_mean_wt, dCO_Ti64_2sigma_wt);

%% Figure: detected O K_alpha signal versus Ti-6Al-4V thickness

figSignal = figure();
figSignal.Position = plotCfg.signalFigurePosition;

hSignalData = errorbar( ...
    thickness_Ti64_nm(retainedIdx), ...
    I_OK(retainedIdx), ...
    dI_OK(retainedIdx), ...
    'o', ...
    'MarkerSize', plotCfg.markerSize, ...
    'LineWidth', plotCfg.errorLineW, ...
    'CapSize', plotCfg.capSize);
hold on;

% Sort the modeled points by thickness while keeping each point paired with
% its matrix absorption coefficient.
[thicknessModelPlot_nm, modelPlotOrder] = sort(thicknessFit_nm);
muO_Ti64_modelPlot = muO_Ti64_fit(modelPlotOrder);

hSignalFit = plot(thicknessModelPlot_nm, ...
    oxygenModels.I_em(CO_Ti64_fit, oxideThickness_nm, ...
    thicknessModelPlot_nm, muO_Ti64_modelPlot), 'r');

hSignalCOCI = plot(thicknessModelPlot_nm, ...
    oxygenModels.I_em(CO_Ti64_fit + dCO_Ti64_fit, oxideThickness_nm, ...
    thicknessModelPlot_nm, muO_Ti64_modelPlot), 'r--');

plot(thicknessModelPlot_nm, ...
    oxygenModels.I_em(CO_Ti64_fit - dCO_Ti64_fit, oxideThickness_nm, ...
    thicknessModelPlot_nm, muO_Ti64_modelPlot), ...
    'r--', 'HandleVisibility', 'off');

hSignalOxideThicknessUnc = plot(thicknessModelPlot_nm, ...
    oxygenModels.I_em(CO_Ti64_fit, oxideThickness_nm + dOxideThickness_nm, ...
    thicknessModelPlot_nm, muO_Ti64_modelPlot), 'g--');

plot(thicknessModelPlot_nm, ...
    oxygenModels.I_em(CO_Ti64_fit, oxideThickness_nm - dOxideThickness_nm, ...
    thicknessModelPlot_nm, muO_Ti64_modelPlot), ...
    'g--', 'HandleVisibility', 'off');

hold off;

if plotCfg.showSignalLegend
    legend([hSignalData hSignalFit hSignalCOCI hSignalOxideThicknessUnc], ...
        {'Data', 'Fit equation', '\pm CI_{95%} C_O', 'Fit \pm \Deltat_{TiO_2}'}, ...
        'Location', 'Best');
else
    legend off;
end

xlabel('Ti-6Al-4V thickness (nm)');
ylabel('O K_\alpha signal (cps/nA)');
title('Detected O K_\alpha signal vs. Ti-6Al-4V thickness');

axSignal = gca;
if ~isempty(plotCfg.signalPlotAreaPosition)
    axSignal.Position = plotCfg.signalPlotAreaPosition;
end

%% Final concentration summary

C_mean_wt = zeros(5, 2);
C_2sigma_wt = zeros(5, 2);

C_mean_wt(:,1) = mean(C_standardRetained_wt, 2);
C_mean_wt(:,2) = mean(C_oxideCorrectedRetained_wt, 2);

C_2sigma_wt(:,1) = 2 * std(C_standardRetained_wt, 0, 2);
C_2sigma_wt(:,2) = 2 * std(C_oxideCorrectedRetained_wt, 0, 2);

elementsShort = {'O', 'Al', 'Ti', 'V', 'Fe'};
elementsLong  = {'Oxygen', 'Aluminum', 'Titanium', 'Vanadium', 'Iron'};
methodNames = {'StandardZetaMethod', 'OxideCorrectedZetaMethod'};

measuredConcentrationTable_wt = array2table(C_mean_wt, ...
    'RowNames', elementsShort, ...
    'VariableNames', methodNames);

figureErrorBarsTable_wt = array2table(C_2sigma_wt, ...
    'RowNames', elementsShort, ...
    'VariableNames', methodNames);

% Calculate the relative error on the mean from a two-sided 95% Student
% confidence interval for both quantification methods:
%
%   standard error = s / sqrt(N)
%   Student error  = t_(0.975,N-1) * standard error
%
% The error is expressed relative to the corresponding mean concentration.
student95RelativeErrorOnMean_pct = zeros(5,2);

student95RelativeErrorOnMean_pct(:,1) = ...
    calcStudent95RelativeErrorOnMean(C_standardRetained_wt);

student95RelativeErrorOnMean_pct(:,2) = ...
    calcStudent95RelativeErrorOnMean(C_oxideCorrectedRetained_wt);

student95RelativeErrorOnMeanTable = array2table( ...
    student95RelativeErrorOnMean_pct, ...
    'RowNames', elementsShort, ...
    'VariableNames', { ...
    'StandardZetaStudent95RelativeErrorOnMean_pct', ...
    'OxideCorrectedZetaStudent95RelativeErrorOnMean_pct'});

disp(' ');
disp('Mean concentration of all retained analyses, in wt%:');
disp(measuredConcentrationTable_wt);

disp(' ');
disp('Two-sigma dispersion of all retained analyses, in wt%:');
disp(figureErrorBarsTable_wt);

disp(' ');
disp('Relative 95% Student errors on the mean for both TEM-EDS methods, in %:');
disp(student95RelativeErrorOnMeanTable);

disp(' ');
disp('Excluded analysis indices:');
disp(excludedIdx);
mean(thickness_Ti64_nm)
disp(' ');
disp('ASTM Grade 23 composition limits used in the figures, in wt%:');
disp('Order: [O  Al  Ti  V  Fe]');
disp([grade23Min_wt; grade23Max_wt]);

%% Composite figure: concentration results

figComposite = figure();
figComposite.Position = plotCfg.compositeFigurePosition;

% Oxygen
ax = subplot(3, 2, 1);
plotElementCategoryAxes_R2018a(ax, ...
    C_mean_wt(1,:), C_2sigma_wt(1,:), grade23Min_wt(1), grade23Max_wt(1), ...
    elementsLong{1}, plotCfg.compositeYAxisLimits{1}, plotCfg.showCompositeLegends, ...
    plotCfg.compositeXLabelOffsets(1), plotCfg.compositeXLabelFontSize, ...
    plotCfg.caseNames, plotCfg.markerSize, plotCfg.capSize, plotCfg.lineW, plotCfg.errorLineW);
setAxesPositionIfDefined(ax, plotCfg.compositePlotAreaPositions(1,:));

% Oxygen, enlarged scale
ax = subplot(3, 2, 2);
plotElementSingleCategoryAxes_R2018a(ax, ...
    C_mean_wt(1,:), C_2sigma_wt(1,:), grade23Min_wt(1), grade23Max_wt(1), ...
    elementsLong{1}, 2, plotCfg.oxygenZoomXLimits, plotCfg.compositeYAxisLimits{2}, ...
    plotCfg.showCompositeLegends, plotCfg.compositeXLabelOffsets(2), ...
    plotCfg.compositeXLabelFontSize, plotCfg.caseNames, plotCfg.markerSize, ...
    plotCfg.capSize, plotCfg.lineW, plotCfg.errorLineW);
setAxesPositionIfDefined(ax, plotCfg.compositePlotAreaPositions(2,:));

% Aluminum
ax = subplot(3, 2, 3);
plotElementCategoryAxes_R2018a(ax, ...
    C_mean_wt(2,:), C_2sigma_wt(2,:), grade23Min_wt(2), grade23Max_wt(2), ...
    elementsLong{2}, plotCfg.compositeYAxisLimits{3}, plotCfg.showCompositeLegends, ...
    plotCfg.compositeXLabelOffsets(3), plotCfg.compositeXLabelFontSize, ...
    plotCfg.caseNames, plotCfg.markerSize, plotCfg.capSize, plotCfg.lineW, plotCfg.errorLineW);
setAxesPositionIfDefined(ax, plotCfg.compositePlotAreaPositions(3,:));

% Titanium
ax = subplot(3, 2, 4);
plotElementCategoryAxes_R2018a(ax, ...
    C_mean_wt(3,:), C_2sigma_wt(3,:), grade23Min_wt(3), grade23Max_wt(3), ...
    elementsLong{3}, plotCfg.compositeYAxisLimits{4}, plotCfg.showCompositeLegends, ...
    plotCfg.compositeXLabelOffsets(4), plotCfg.compositeXLabelFontSize, ...
    plotCfg.caseNames, plotCfg.markerSize, plotCfg.capSize, plotCfg.lineW, plotCfg.errorLineW);
setAxesPositionIfDefined(ax, plotCfg.compositePlotAreaPositions(4,:));

% Vanadium
ax = subplot(3, 2, 5);
plotElementCategoryAxes_R2018a(ax, ...
    C_mean_wt(4,:), C_2sigma_wt(4,:), grade23Min_wt(4), grade23Max_wt(4), ...
    elementsLong{4}, plotCfg.compositeYAxisLimits{5}, plotCfg.showCompositeLegends, ...
    plotCfg.compositeXLabelOffsets(5), plotCfg.compositeXLabelFontSize, ...
    plotCfg.caseNames, plotCfg.markerSize, plotCfg.capSize, plotCfg.lineW, plotCfg.errorLineW);
setAxesPositionIfDefined(ax, plotCfg.compositePlotAreaPositions(5,:));

% Iron
ax = subplot(3, 2, 6);
plotElementCategoryAxes_R2018a(ax, ...
    C_mean_wt(5,:), C_2sigma_wt(5,:), grade23Min_wt(5), grade23Max_wt(5), ...
    elementsLong{5}, plotCfg.compositeYAxisLimits{6}, plotCfg.showCompositeLegends, ...
    plotCfg.compositeXLabelOffsets(6), plotCfg.compositeXLabelFontSize, ...
    plotCfg.caseNames, plotCfg.markerSize, plotCfg.capSize, plotCfg.lineW, plotCfg.errorLineW);
setAxesPositionIfDefined(ax, plotCfg.compositePlotAreaPositions(6,:));

applyPlotStyle_R2018a(plotCfg.lineW, plotCfg.errorLineW, plotCfg.markerLineW, ...
    plotCfg.titleFS, plotCfg.labelFS, plotCfg.legendFS, plotCfg.axesFS);

%% Local helper functions

function relativeError_pct = calcStudent95RelativeErrorOnMean(C_wt)
% Calculate the relative 95% Student error on the mean for each element.
%
% For each row, the absolute error on the mean is the half-width of the
% two-sided 95% confidence interval:
%
%   errorOnMean = t_(0.975,n-1) * s / sqrt(n)
%
% The reported value is abs(errorOnMean / meanConcentration) * 100.

nElements = size(C_wt, 1);
relativeError_pct = NaN(nElements, 1);

for iElement = 1:nElements
    concentrations = C_wt(iElement, :);
    concentrations = concentrations(isfinite(concentrations));

    nMeasurements = numel(concentrations);

    if nMeasurements < 2
        continue;
    end

    meanConcentration = mean(concentrations);

    if meanConcentration == 0
        continue;
    end

    standardErrorOnMean = std(concentrations, 0) / sqrt(nMeasurements);
    studentCriticalValue = tinv(0.975, nMeasurements - 1);
    absoluteErrorOnMean = studentCriticalValue * standardErrorOnMean;

    relativeError_pct(iElement) = ...
        abs(absoluteErrorOnMean / meanConcentration) * 100;
end

end

function C_normalized = normalizeCompositionColumns(C)
% Normalize the composition of each analysis to a total mass fraction of one.

compositionSums = sum(C, 1);

if any(~isfinite(compositionSums)) || any(compositionSums <= 0)
    error('The calculated matrix composition contains invalid analysis points.');
end

C_normalized = bsxfun(@rdivide, C, compositionSums);

end

function [C_est, dC_est, t_est_nm, dt_est_nm, info] = quantifyWithNativeOxideCorrection( ...
    rhoMatrix, I_meas, dI_meas, massAbsCoeff, zeta, dzeta, alpha, beta, ...
    oxideThickness_nm, dOxideThickness_nm, rhoOxide, C_oxide, optsCorr, optsZeta)
% Quantify the Ti-6Al-4V matrix by iterative correction of the native-oxide signal.
%
% The measured intensities are first quantified without oxide correction.
% At each iteration, the current matrix composition and thickness are used
% to calculate the oxide-generated X-ray signal and attenuation through the
% upper oxide layer. The corrected matrix intensities are then quantified
% again until the composition converges.

if nargin < 13 || isempty(optsCorr)
    optsCorr = struct();
end
if nargin < 14 || isempty(optsZeta)
    optsZeta = struct();
end

if ~isfield(optsCorr, 'nIterMax'), optsCorr.nIterMax = 30; end
if ~isfield(optsCorr, 'tol'), optsCorr.tol = 1e-8; end
if ~isfield(optsCorr, 'clampNegativeIcorr'), optsCorr.clampNegativeIcorr = true; end

[nElem, nPts] = size(I_meas);
zeta = zeta(:);
dzeta = dzeta(:);
C_oxide = C_oxide(:);

if size(dI_meas,1) ~= nElem || size(dI_meas,2) ~= nPts
    error('dI_meas must have the same size as I_meas.');
end
if any(size(massAbsCoeff) ~= [nElem nElem])
    error('massAbsCoeff must be a square nElem x nElem matrix.');
end
if numel(zeta) ~= nElem || numel(dzeta) ~= nElem || numel(C_oxide) ~= nElem
    error('zeta, dzeta, and C_oxide must each contain nElem values.');
end
if any(~isfinite(C_oxide)) || any(C_oxide < 0)
    error('C_oxide must contain finite, non-negative mass fractions.');
end

% Normalize the oxide composition to remove small rounding differences.
oxideCompositionSum = sum(C_oxide);
if oxideCompositionSum <= 0
    error('C_oxide must contain at least one positive mass fraction.');
end
if abs(oxideCompositionSum - 1) > 1e-4
    error('C_oxide must contain mass fractions that sum to 1, within rounding tolerance.');
end
C_oxide = C_oxide ./ oxideCompositionSum;

% Effective oxide absorption coefficient for each emitted line.
muOxideByLine = massAbsCoeff * C_oxide;

% Initial zeta-factor quantification before oxide correction.
[C_est, t_init_nm, dC_est, dt_init_nm, convInfo0] = quantifyZetaTEMEDS( ...
    rhoMatrix, I_meas, massAbsCoeff, zeta, dI_meas, dzeta, alpha, beta, optsZeta);

C_est = max(C_est, 0);
t_est_nm = t_init_nm(:);
dt_est_nm = dt_init_nm(:);

info.convInfo0 = convInfo0;
info.muOxideByLine = muOxideByLine;
info.iterations = [];

geometryFactor = sin(beta) / cos(beta - alpha);
if ~isfinite(geometryFactor) || geometryFactor <= 0
    error('Invalid detector geometry. The absorption geometry factor must be positive and finite.');
end

for iIter = 1:optsCorr.nIterMax
    C_previous = C_est;

    % Matrix absorption coefficient for each X-ray line and analysis.
    muMatrixByLineAndPoint = massAbsCoeff * C_est;

    % Transmission through the upper oxide layer. The value is common to all
    % analyses because the oxide thickness and composition are fixed.
    T_top = exp(-(muOxideByLine .* rhoOxide .* oxideThickness_nm .* 1E-7) .* geometryFactor);
    dT_top = abs(T_top .* (muOxideByLine .* rhoOxide .* 1E-7 .* geometryFactor) .* dOxideThickness_nm);

    I_oxide = zeros(nElem, nPts);
    dI_oxide = zeros(nElem, nPts);

    for iElem = 1:nElem
        if C_oxide(iElem) <= 0
            continue;
        end

        oxideSignal = calcOxideSignalForIterativeCorrection( ...
            C_oxide(iElem), muOxideByLine(iElem), muMatrixByLineAndPoint(iElem,:), ...
            rhoOxide, rhoMatrix, zeta(iElem), dzeta(iElem), ...
            oxideThickness_nm, dOxideThickness_nm, t_est_nm(:)', dt_est_nm(:)', ...
            alpha, beta);

        I_oxide(iElem,:) = oxideSignal.I_oxide_em;
        dI_oxide(iElem,:) = oxideSignal.dI_oxide_em;
    end

    I_corrected = zeros(nElem, nPts);
    dI_corrected = zeros(nElem, nPts);

    for iElem = 1:nElem
        numerator = I_meas(iElem,:) - I_oxide(iElem,:);
        I_corrected(iElem,:) = numerator ./ T_top(iElem);
        dI_corrected(iElem,:) = sqrt( ...
            (dI_meas(iElem,:) ./ T_top(iElem)).^2 + ...
            (dI_oxide(iElem,:) ./ T_top(iElem)).^2 + ...
            ((numerator .* dT_top(iElem)) ./ (T_top(iElem).^2)).^2);
    end

    I_corrected(~isfinite(I_corrected)) = 0;
    dI_corrected(~isfinite(dI_corrected)) = 0;

    if optsCorr.clampNegativeIcorr
        I_corrected(I_corrected < 0) = 0;
    end

    [C_est, t_new_nm, dC_est, dt_new_nm, convInfoIter] = quantifyZetaTEMEDS( ...
        rhoMatrix, I_corrected, massAbsCoeff, zeta, dI_corrected, dzeta, alpha, beta, optsZeta);

    C_est = max(C_est, 0);
    t_est_nm = t_new_nm(:);
    dt_est_nm = dt_new_nm(:);

    deltaC = max(abs(C_est(:) - C_previous(:)));

    info.iterations(iIter).T_top = T_top;
    info.iterations(iIter).dT_top = dT_top;
    info.iterations(iIter).I_oxide = I_oxide;
    info.iterations(iIter).dI_oxide = dI_oxide;
    info.iterations(iIter).I_corrected = I_corrected;
    info.iterations(iIter).dI_corrected = dI_corrected;
    info.iterations(iIter).deltaC = deltaC;
    info.iterations(iIter).convInfoZeta = convInfoIter;

    fprintf('  Oxide-correction iteration %2d   max|dC| = %.3e\n', iIter, deltaC);

    if deltaC < optsCorr.tol
        fprintf('  Oxide correction converged after %d iterations.\n\n', iIter);
        break;
    end
end

info.nIterDone = numel(info.iterations);

end

function oxideSignal = calcOxideSignalForIterativeCorrection( ...
    C_oxide_elem, mu_oxide, mu_matrix, rho_oxide, rho_matrix, zeta, dzeta, ...
    oxideThickness_nm, dOxideThickness_nm, matrixThickness_nm, dMatrixThickness_nm, alpha, beta)
% Calculate the X-ray signal emitted by both oxide layers.

qe = 1.602217663E-19; % elementary charge, C

I_oxide_gen = rho_oxide .* oxideThickness_nm .* 1E-7 .* C_oxide_elem .* 1E-9 ./ qe ./ zeta;
dI_oxide_gen_t = rho_oxide .* dOxideThickness_nm .* 1E-7 .* C_oxide_elem .* 1E-9 ./ qe ./ zeta;
dI_oxide_gen_zeta = abs(I_oxide_gen ./ zeta) .* dzeta;
dI_oxide_gen = sqrt(dI_oxide_gen_t.^2 + dI_oxide_gen_zeta.^2);

geometryFactor = sin(beta) / cos(beta - alpha);

T_matrix = exp(-mu_matrix .* rho_matrix .* matrixThickness_nm .* 1E-7 .* geometryFactor);
dT_matrix = abs(mu_matrix .* rho_matrix .* 1E-7 .* geometryFactor .* T_matrix .* dMatrixThickness_nm);

T_oxide = exp(-mu_oxide .* rho_oxide .* oxideThickness_nm .* 1E-7 .* geometryFactor);
dT_oxide = abs(mu_oxide .* rho_oxide .* 1E-7 .* geometryFactor .* T_oxide .* dOxideThickness_nm);

A_oxide = calcAbsorptionFactor(oxideThickness_nm, mu_oxide, rho_oxide, alpha, beta);
dA_oxide = calcAbsorptionFactorUncertainty(oxideThickness_nm, dOxideThickness_nm, mu_oxide, rho_oxide, alpha, beta);

I_oxide_em = I_oxide_gen .* (1./A_oxide + (T_matrix .* T_oxide) ./ A_oxide);

dI_oxide_em = sqrt( ...
    ((1./A_oxide + (T_matrix .* T_oxide) ./ A_oxide) .* dI_oxide_gen).^2 + ...
    (I_oxide_gen .* (-(1 + T_matrix .* T_oxide) ./ (A_oxide.^2)) .* dA_oxide).^2 + ...
    (I_oxide_gen .* (T_oxide ./ A_oxide) .* dT_matrix).^2 + ...
    (I_oxide_gen .* (T_matrix ./ A_oxide) .* dT_oxide).^2);

oxideSignal.I_oxide_em = I_oxide_em;
oxideSignal.dI_oxide_em = dI_oxide_em;

end

function A = calcAbsorptionFactor(thickness_nm, mu, rho, alpha, beta)
% Calculate the absorption correction factor of a homogeneous layer.

thickness_cm = thickness_nm * 1E-7;
k = mu * rho * sin(beta) / cos(beta - alpha);
x = k * thickness_cm;
A = x ./ (1 - exp(-x));

end

function dA = calcAbsorptionFactorUncertainty(thickness_nm, dThickness_nm, mu, rho, alpha, beta)
% Calculate the first-order uncertainty in the absorption correction factor
% arising from the layer-thickness uncertainty.

thickness_cm = thickness_nm * 1E-7;
dThickness_cm = dThickness_nm * 1E-7;
k = mu * rho * sin(beta) / cos(beta - alpha);
x = k .* thickness_cm;
dA = k * dThickness_cm .* abs(((1 - exp(-x)) - x.*exp(-x)) .* (1 - exp(-x)).^-2);

end

function models = calcIntensityModels(C_oxide_elem, mu_oxide, rho_oxide, rho_matrix, zeta, oxideThickness_nm, alpha, beta)
% Create function handles for the analytical oxide-layer intensity model.
%
% The matrix mass absorption coefficient is supplied at evaluation time so
% that each analysis is calculated with its own value.

I_em = @(C_matrix, t_oxide, t_matrix, mu_matrix) ...
    evaluateOxideLayerIntensityPointwise( ...
    C_matrix, t_oxide, t_matrix, mu_matrix, C_oxide_elem, mu_oxide, ...
    rho_oxide, rho_matrix, zeta, alpha, beta);

I_em_fixedOxideThickness = @(C_matrix, t_matrix, mu_matrix) ...
    evaluateOxideLayerIntensityPointwise( ...
    C_matrix, oxideThickness_nm, t_matrix, mu_matrix, C_oxide_elem, mu_oxide, ...
    rho_oxide, rho_matrix, zeta, alpha, beta);

models.I_em = I_em;
models.I_em_fixedOxideThickness = I_em_fixedOxideThickness;

end

function I_em = evaluateOxideLayerIntensityPointwise( ...
    C_matrix, t_oxide, t_matrix, mu_matrix, C_oxide_elem, mu_oxide, ...
    rho_oxide, rho_matrix, zeta, alpha, beta)
% Evaluate the analytical oxide-layer intensity for each analysis.

qe = 1.602217663E-19;
zeta_inv = 1 / (1E-9 / qe / zeta);
geometryFactor = sin(beta) / cos(beta - alpha);

t_matrix = t_matrix(:);
mu_matrix = mu_matrix(:);

if numel(mu_matrix) == 1 && numel(t_matrix) > 1
    mu_matrix = repmat(mu_matrix, numel(t_matrix), 1);
elseif numel(mu_matrix) ~= numel(t_matrix)
    error('mu_matrix must be scalar or contain one value per matrix thickness.');
end

k_matrix = mu_matrix .* rho_matrix .* geometryFactor;
k_oxide  = mu_oxide .* rho_oxide .* geometryFactor;

I_em = (1/zeta_inv) .* ( ...
    (rho_matrix .* C_matrix) ./ (k_matrix .* exp(k_oxide .* t_oxide .* 1E-7)) .* ...
    (1 - exp(-k_matrix .* t_matrix .* 1E-7)) + ...
    (rho_oxide .* C_oxide_elem) ./ k_oxide .* ...
    (1 - exp(-k_oxide .* t_oxide .* 1E-7)) .* ...
    (1 + exp(-(k_matrix .* t_matrix .* 1E-7 + ...
    k_oxide .* t_oxide .* 1E-7))));

end

function model = calcConcentrationModel(I, C_oxide_elem, mu_oxide, mu_matrix, rho_oxide, rho_matrix, zeta, dzeta, oxideThickness_nm, dOxideThickness_nm, matrixThickness_nm, alpha, beta)
% Create function handles for calculating matrix concentration and uncertainty.
%
% The matrix mass absorption coefficient may be a scalar or a vector with
% one value for each analysis.

matrixThickness_nm = matrixThickness_nm(:);
mu_matrix = mu_matrix(:);

if numel(mu_matrix) ~= 1 && numel(mu_matrix) ~= numel(matrixThickness_nm)
    error('mu_matrix must be scalar or contain one value per analysis point.');
end

covar = corr(I(:), matrixThickness_nm);
qe = 1.602217663E-19;
zeta_inv = 1 / (1E-9 / qe / zeta);
dzeta_inv = 1E9 * qe * dzeta;

k_matrix = mu_matrix .* rho_matrix .* sin(beta) ./ cos(beta - alpha);
k_oxide  = mu_oxide  .* rho_oxide  .* sin(beta) ./ cos(beta - alpha);

C_vol_calc = @(I_meas, t_matrix) ( ...
    (I_meas .* zeta_inv) ...
    - (rho_oxide .* C_oxide_elem) ./ k_oxide .* (1 - exp(-k_oxide .* oxideThickness_nm * 1E-7)) ...
    .* (1 + exp(-(k_matrix .* t_matrix * 1E-7 + k_oxide .* oxideThickness_nm * 1E-7))) ) ...
    .* (k_matrix .* exp(k_oxide .* oxideThickness_nm * 1E-7)) ...
    ./ (rho_matrix .* (1 - exp(-k_matrix .* t_matrix * 1E-7)));

dC_vol_calc = @(I_meas, t_matrix, dI_meas, dT_matrix) feval( ...
    @(E2,E6,E26,S,N,D) sqrt( ...
    ((zeta_inv .* N ./ D) .* dI_meas).^2 + ...
    ((I_meas .* N ./ D) .* dzeta_inv).^2 + ...
    ((1E-7 .* ( (-(rho_oxide .* C_oxide_elem) .* (E2 .* (1+E26) - (1-E2) .* E26)) .* N ...
    + S .* N .* k_oxide) ./ D) .* dOxideThickness_nm).^2 + ...
    ((1E-7 .* N .* ( ((rho_oxide .* C_oxide_elem) ./ k_oxide .* k_matrix .* (1-E2) .* E26) ./ D ...
    - S .* (rho_matrix .* k_matrix .* E6) ./ (D.^2))) .* dT_matrix).^2 + ...
    2 .* (zeta_inv .* N ./ D) .* (1E-7 .* N .* ( ((rho_oxide .* C_oxide_elem) ./ k_oxide .* k_matrix .* (1-E2) .* E26) ./ D ...
    - S .* (rho_matrix .* k_matrix .* E6) ./ (D.^2))) ...
    .* (covar .* dI_meas .* dT_matrix) ), ...
    exp(-k_oxide .* oxideThickness_nm * 1E-7), ...
    exp(-k_matrix .* t_matrix * 1E-7), ...
    exp(-(k_matrix .* t_matrix * 1E-7 + k_oxide .* oxideThickness_nm * 1E-7)), ...
    (I_meas .* zeta_inv) ...
    - (rho_oxide .* C_oxide_elem) ./ k_oxide .* (1 - exp(-k_oxide .* oxideThickness_nm * 1E-7)) ...
    .* (1 + exp(-(k_matrix .* t_matrix * 1E-7 + k_oxide .* oxideThickness_nm * 1E-7))), ...
    (k_matrix .* exp(k_oxide .* oxideThickness_nm * 1E-7)), ...
    (rho_matrix .* (1 - exp(-k_matrix .* t_matrix * 1E-7))) );

model.C_vol_calc = C_vol_calc;
model.dC_vol_calc = dC_vol_calc;

end

function plotElementCategoryAxes_R2018a(ax, C_mean_elem, C_2sigma_elem, C_min, C_max, ttl, yLimits, showLegend, xLabelOffset, xLabelFontSize, caseNames, markerSize, capSize, lineW, errorLineW)
% Plot both quantification results for one element.

xValues = 1:2;
axes(ax);
hold(ax, 'on');

hData = errorbar(ax, xValues, C_mean_elem, C_2sigma_elem, ...
    'ko', ...
    'LineStyle', 'none', ...
    'MarkerFaceColor', 'k', ...
    'MarkerSize', markerSize, ...
    'LineWidth', errorLineW, ...
    'CapSize', capSize);

hASTMmax = plot(ax, [0.5 2.5], [C_max C_max], 'r--', 'LineWidth', lineW);
plot(ax, [0.5 2.5], [C_min C_min], 'r--', 'LineWidth', lineW, 'HandleVisibility', 'off');

xlim(ax, [0.5 2.5]);
if ~isempty(yLimits)
    ylim(ax, yLimits);
end

set(ax, 'XTick', xValues);
set(ax, 'XTickLabel', []);
ylabel(ax, 'Concentration (wt%)');
title(ax, ttl);
grid(ax, 'on');
box(ax, 'on');

addCategoryLabels(ax, xValues, caseNames, xLabelOffset, xLabelFontSize);

if showLegend
    legend(ax, [hData hASTMmax], ...
        {'Concentration uncertainty', 'ASTM Grade 23 min/max'}, ...
        'Location', 'Best');
else
    legend(ax, 'off');
end

hold(ax, 'off');

end

function plotElementSingleCategoryAxes_R2018a(ax, C_mean_elem, C_2sigma_elem, C_min, C_max, ttl, iCaseToPlot, xLimits, yLimits, showLegend, xLabelOffset, xLabelFontSize, caseNames, markerSize, capSize, lineW, errorLineW)
% Plot the oxide-corrected oxygen result in the zoomed panel.

xValue = iCaseToPlot;
axes(ax);
hold(ax, 'on');

hData = errorbar(ax, xValue, C_mean_elem(iCaseToPlot), C_2sigma_elem(iCaseToPlot), ...
    'ko', ...
    'LineStyle', 'none', ...
    'MarkerFaceColor', 'k', ...
    'MarkerSize', markerSize, ...
    'LineWidth', errorLineW, ...
    'CapSize', capSize);

hASTMmax = plot(ax, xLimits, [C_max C_max], 'r--', 'LineWidth', lineW);
plot(ax, xLimits, [C_min C_min], 'r--', 'LineWidth', lineW, 'HandleVisibility', 'off');

xlim(ax, xLimits);
if ~isempty(yLimits)
    ylim(ax, yLimits);
end

set(ax, 'XTick', xValue);
set(ax, 'XTickLabel', []);
ylabel(ax, 'Concentration (wt%)');
title(ax, [ttl ' (magnified)']);
grid(ax, 'on');
box(ax, 'on');

addCategoryLabels(ax, xValue, caseNames(iCaseToPlot), xLabelOffset, xLabelFontSize);

if showLegend
    legend(ax, [hData hASTMmax], ...
        {'Concentration uncertainty', 'ASTM Grade 23 min/max'}, ...
        'Location', 'Best');
else
    legend(ax, 'off');
end

hold(ax, 'off');

end

function addCategoryLabels(ax, xValues, caseNames, xLabelOffset, xLabelFontSize)
% Place multi-line method labels below the x-axis.

yLimits = ylim(ax);
yText = yLimits(1) - xLabelOffset * diff(yLimits);

for iCase = 1:numel(xValues)
    text(ax, xValues(iCase), yText, caseNames{iCase}, ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'top', ...
        'FontSize', xLabelFontSize, ...
        'Clipping', 'off');
end

end

function setAxesPositionIfDefined(ax, positionVector)
% Apply a manually specified axes position when all values are finite.

if all(isfinite(positionVector))
    ax.Position = positionVector;
end

end

function applyPlotStyle_R2018a(lineW, errorLineW, markerLineW, titleFS, labelFS, legendFS, axesFS)
% Apply consistent line widths and font sizes to the open figures.

if nargin < 1 || isempty(lineW),       lineW       = 1.5; end
if nargin < 2 || isempty(errorLineW),  errorLineW  = lineW; end
if nargin < 3 || isempty(markerLineW), markerLineW = lineW; end
if nargin < 4 || isempty(titleFS),     titleFS     = 16; end
if nargin < 5 || isempty(labelFS),     labelFS     = 14; end
if nargin < 6 || isempty(legendFS),    legendFS    = 12; end
if nargin < 7 || isempty(axesFS),      axesFS      = 12; end

set(groot, 'defaultLineLineWidth', lineW);
set(groot, 'defaultAxesFontSize', axesFS);
set(groot, 'defaultTextFontSize', labelFS);
set(groot, 'defaultLegendFontSize', legendFS);
set(groot, 'defaultAxesTitleFontSizeMultiplier', 1);
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1);

figs = findall(groot, 'Type', 'figure');

for iFig = 1:numel(figs)
    axs = findall(figs(iFig), 'Type', 'axes');

    for iAx = 1:numel(axs)
        axs(iAx).FontSize = axesFS;
        axs(iAx).Title.FontSize  = titleFS;
        axs(iAx).XLabel.FontSize = labelFS;
        axs(iAx).YLabel.FontSize = labelFS;
        axs(iAx).ZLabel.FontSize = labelFS;

        ln = findall(axs(iAx), 'Type', 'line');
        for k = 1:numel(ln)
            if strcmp(ln(k).Marker, 'o')
                ln(k).LineWidth = markerLineW;
            else
                ln(k).LineWidth = lineW;
            end
        end

        eb = findall(axs(iAx), 'Type', 'errorbar');
        for k = 1:numel(eb)
            eb(k).LineWidth = errorLineW;
        end
    end

    lg = findall(figs(iFig), 'Type', 'legend');
    for iLg = 1:numel(lg)
        lg(iLg).FontSize = legendFS;
    end
end

end

function cfg = getFigureSettings_LMCore()
% Figure layout, font, marker, and legend settings.

cfg.lineW       = 1.2;
cfg.errorLineW  = 1.2;
cfg.markerLineW = 1.2;
cfg.markerSize  = 6;
cfg.capSize     = 8;

cfg.titleFS  = 15;
cfg.labelFS  = 13;
cfg.legendFS = 12;
cfg.axesFS   = 12;

cfg.showSignalLegend = true;
cfg.showCompositeLegends = false;

cfg.signalFigurePosition = [-1000 300 650 450];
cfg.signalPlotAreaPosition = [0.15 0.16 0.78 0.74];

cfg.compositeFigurePosition = [550 55 830 850];
cfg.compositePlotAreaPositions = [ ...
    0.10 0.74 0.33 0.20; ... % O
    0.58 0.74 0.33 0.20; ... % O zoom
    0.10 0.41 0.33 0.20; ... % Al
    0.58 0.41 0.33 0.20; ... % Ti
    0.10 0.08 0.33 0.20; ... % V
    0.58 0.08 0.33 0.20];    % Fe

cfg.compositeYAxisLimits = { ...
    [-0.70  4.50], ... % O
    [-0.70  0.90], ... % O zoom
    [5.00   7.00], ... % Al
    [86.00 92.00], ... % Ti
    [1.50   4.80], ... % V
    [0.00   0.30]};    % Fe

cfg.oxygenZoomXLimits = [1.50 2.50];

cfg.compositeXLabelOffsets = [0.10; 0.10; 0.10; 0.10; 0.10; 0.10];
cfg.compositeXLabelFontSize = 10;

cfg.caseNames = { ...
    {'standard zeta', 'method'}, ...
    {'oxide-corrected', 'zeta method'}};

end