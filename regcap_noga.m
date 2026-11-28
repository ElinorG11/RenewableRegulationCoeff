function results = regcap_noga(dataDir)
%REGCAP_NOGA  Frequency-free estimation of fleet regulation shares on NOGA data.
%
%   results = REGCAP_NOGA(dataDir) runs the three-stage estimator of Section II
%   (Methodology, frequency-free formulation) on the public 5-minute series of
%   the Israeli system operator (NOGA), and produces five figures and two
%   tables. No system frequency is used.
%
%   dataDir is the folder that holds the NOGA Excel exports (default: current
%   folder). Call it as   results = regcap_noga;   or   regcap_noga('D:\noga');
%
% -------------------------------------------------------------------------
% 1. TWO MODES (P.mode in the USER SETTINGS)
% -------------------------------------------------------------------------
%   'hybrid' (default)  Proof of concept with known coefficients. The fleet
%            outputs are built from eq. (4) with prescribed coefficients P.R,
%            while the demand, its forecast and the shapes of all schedules
%            come from the published series:
%              - available wind and solar power = published wind and PV output;
%              - solar schedule = available power * (1 + daily error + intraday
%                error), with relative errors P.sigDaily (one value per day)
%                and P.sigIntra (correlation time P.corrMin);
%              - wind and storage schedules = hourly means of the published
%                wind and storage outputs;
%              - conventional schedule closes the clearing relation, eq. (2),
%                with a residual rho of P.sigRho MW;
%              - the solar fleet responds only while it produces and the
%                storage fleet only while it discharges, so that
%                beta = sum of R_i over the responding fleets;
%              - fleet output, eq. (4):
%                   P_i = P_ref,i + (R_i/beta) * (e_L - e_R - rho) + noise,
%                with metering noise of P.sigMeter MW.
%            The estimator then sees only the fleet outputs, the demand and
%            the forecast, and the estimates are compared with P.R.
%   'real'   The estimator is applied to the published fleet outputs as they
%            are. No coefficients are prescribed.
%
% -------------------------------------------------------------------------
% 2. DATA FILES
% -------------------------------------------------------------------------
%   USED (searched in dataDir by name pattern, any prefix is allowed):
%     *SystemDemand*.xlsx    col 3  day-ahead demand forecast  -> PLhat
%                            col 5  actual demand              -> PL
%     *Energy*part3*.xlsx    col 3 coal, 4 gas, 5 diesel, 6 fuel oil, 8 other,
%                            10 solar thermal, 12 biogas, 13 demand response
%                                                   -> PT (conventional, 'real' mode)
%                            col 9  photovoltaic    -> PS (solar)
%                            col 11 wind            -> PW (wind)
%     *Renewable*.xlsx       col 7  photovoltaic combined with storage
%     *Storage*.xlsx         col 3  pumped storage, col 4 batteries (signed:
%                            discharging > 0, charging < 0)
%                            pumped + batteries + PV-with-storage -> PB (storage)
%   NOT USED:
%     *Energy*part1*, *Energy*part2*   they end on 31/07/2025, whereas the signed
%                            storage series starts only on 16/07/2025, so part 3
%                            (01/08/2025 - 28/09/2026) covers the usable period.
%     *CO2_emmisions*.xlsx   emissions are not part of the method.
%     weather_tel_aviv_hourly.csv   weather is not part of the method (and the
%                            file ends on 31/12/2025, before the estimation window).
%   No other public data are used.
%
%   File layout (all four files): row 1 = download stamp, row 2 = Hebrew
%   headers, data from row 3; column 1 = date, column 2 = time of day, one
%   row per 5 minutes, values in MW, the text '-' marks a missing value.
%   The Energy file writes some time stamps one second early (e.g. 00:04:59);
%   all stamps are therefore rounded to the nearest 5 minutes.
%
%   Data conventions that matter for the method:
%     * "Actual demand" equals total generation minus storage charging. The
%       day-ahead forecast refers to this demand. The storage fleet is therefore
%       taken with its sign, so that  PT + PB + PW + PS = PL  (power balance).
%     * The day-ahead forecast is constant over half-hour blocks.
%
% -------------------------------------------------------------------------
% 3. ALGORITHM (equation numbers refer to Section II)
% -------------------------------------------------------------------------
%   Model, eq. (6):   dP_i[k] = dP_ref,i[k] + s_i (de_L[k] - de_R[k] - drho[k])
%   with the share s_i = R_i / beta and the load forecast error e_L = PL - PLhat.
%
%   Preparation
%     a. Remove samples with missing data or with |PT+PB+PW+PS-PL| > balThr.
%     b. Remove days with a clock change or with more than 2 h of missing
%        samples, and keep the nDays most recent remaining days.
%     c. Average over market intervals of tau = 15 min and take differences
%        between consecutive intervals (eq. (5)). An increment is valid when
%        all samples of both intervals are valid.
%     d. Night set N: solar output < nightMW in the interval and its predecessor.
%        Day set D:   solar output > dayFrac * solar peak in both.
%        Both sets:   storage output > 0 in both (storage is discharging).
%   Stage 1 (RANSAC, eqs. (7)-(8)), run on N for the conventional and storage
%   fleets and on D for the storage fleet:
%     - candidates: single intervals with |de_L| >= e_exc = median|de_L|,
%       candidate slope b = dP_i / de_L (line through the origin);
%     - keep the candidate with the smallest piMin-quantile of |residual|;
%       initial tolerance eps0 = 3*quantile / Phi^-1((1+piMin)/2);
%     - refine: eps = 3*1.4826*median(|residual| <= eps) until it stops changing;
%     - the supporting set S is the largest set within eps over all candidates;
%     - share  s_i = sum(dP_i.*de_L) / sum(de_L.^2)  over S            (eq. (8)).
%   Stage 2 (sum rule, eq. (9)):   s_W(N) = 1 - s_T(N) - s_B(N)
%   Stage 3 (eq. (10)):            r_S    = s_B(N) / s_B(D) - 1
%   Normalised coefficients r_i = R_i / beta_N:
%       r_T = s_T(N),  r_B = s_B(N),  r_W = s_W(N),  r_S as above.
%   Confidence intervals: 95 % percentile bootstrap over whole days.
%   Window sweep: the same estimate on the P.windows most recent days.
%
%   Validity checks
%     * Stage 1 needs a supporting fraction pi >= piMin; the tolerance eps is
%       reported with it (Table 2).
%     * Stage 3 divides two storage shares. The solar coefficient is reported
%       as NaN ("not identified") unless the bootstrap intervals of both
%       shares lie above zero.
%
% -------------------------------------------------------------------------
% 4. OUTPUT
% -------------------------------------------------------------------------
%   Tables (printed, returned in results, saved as CSV):
%     Table 1  results.T1  normalised coefficients: prescribed value, estimate,
%              95 % interval, error in percent, and the absolute coefficient
%              R = r * beta_N in MW s/rad and in MW/Hz. The absolute values
%              use the prescribed beta_N and exist in 'hybrid' mode only.
%     Table 2  results.T2  first stage: number of intervals, supporting
%              fraction, tolerance, prescribed and estimated share, interval.
%   Figures (saved as PDF):
%     fig1_day_timeseries      one day: fleet outputs, demand against forecast,
%                              load forecast error and its interval average
%     fig2_stage1_ransac       first stage: increments against de_L, supporting
%                              set, fit (8) and tolerance band
%     fig3_excitation_sets     daily profile of the regressor <de_L> and share
%                              of days on which each interval belongs to N, D
%     fig4_coefficient_errors  estimation error of the four coefficients with
%                              95 % intervals (the estimates in 'real' mode)
%     fig5_window_convergence  estimates against the window length
%   Other fields: results.est, results.ci ([s_T(N) s_B(N) s_W(N) s_B(D) r_S]),
%     results.piHat, results.epsTol, results.stage3Valid, results.window,
%     results.sweep, results.P.
%   Files are written to dataDir/regcap_results when P.saveOutput is true.
%
%   Figure style: no title, font size 30 (Times New Roman, LaTeX interpreter),
%   grid, line width 2, marker size 8, white background, ColorBrewer colours,
%   mathematical minus signs, no text annotations, minimal legends.
%
%   Requirements: MATLAB R2020a or later, no toolboxes. The first run reads
%   the Excel files (about a minute) and stores regcap_noga_cache.mat in
%   dataDir; later runs load the cache. Delete it after replacing the data.
%   The estimation with bootstrap and window sweep takes a few minutes.

if nargin < 1, dataDir = pwd; end

%% ------------------------------ USER SETTINGS ----------------------------
P.mode     = 'hybrid';  % 'hybrid': outputs from eq. (4) with prescribed P.R
                        % 'real'  : published fleet outputs
P.nDays    = 90;     % estimation window: number of most recent valid days
P.tau      = 15;     % market interval [min] (multiple of 5)
P.balThr   = 50;     % balance threshold [MW]
P.K        = 1000;   % RANSAC trials
P.piMin    = 0.2;    % minimum supporting fraction pi_min
P.nightMW  = 1;      % night: solar output below this value [MW]
P.dayFrac  = 0.10;   % day: solar output above this fraction of the solar peak
P.nBoot    = 200;    % bootstrap resamples of whole days (use 500 for the paper)
P.seed     = 1;      % random seed (synthesis, RANSAC draws and bootstrap)
P.useCache = true;   % reuse regcap_noga_cache.mat when it exists

% settings of the 'hybrid' mode only
P.R        = [600 80 10 -40];  % prescribed R_T, R_B, R_W, R_S [MW s/rad]
P.sigDaily = 0.05;   % daily clearness error of the solar schedule (relative)
P.sigIntra = 0.03;   % intraday error of the solar schedule (relative)
P.corrMin  = 120;    % correlation time of the intraday error [min]
P.sigRho   = 5;      % clearing residual rho [MW]
P.sigMeter = 3;      % metering noise of every fleet output [MW]

% window sweep and output
P.windows    = 15:15:90;  % window lengths of the convergence figure [days]
P.nBootSweep = 100;       % bootstrap resamples per window length
P.saveOutput = true;      % write PDF figures and CSV tables

%% ------------------------------ 1. LOAD DATA -----------------------------
cacheFile = fullfile(dataDir, 'regcap_noga_cache.mat');
if P.useCache && isfile(cacheFile)
    C = load(cacheFile);
else
    [tDem, Dem] = read_noga(find_file(dataDir, '*SystemDemand*.xlsx'), [3 5]);
    [tEn,  En]  = read_noga(find_file(dataDir, '*Energy*part3*.xlsx'), [3 4 5 6 8 10 12 13 9 11]);
    [tRen, Ren] = read_noga(find_file(dataDir, '*Renewable*.xlsx'), 7);
    [tSto, Sto] = read_noga(find_file(dataDir, '*Storage*.xlsx'), [3 4]);

    % common 5-minute grid of whole days covered by the Energy file
    C.t = (dateshift(min(tEn), 'start', 'day') : minutes(5) : ...
           dateshift(max(tEn), 'start', 'day') + hours(24) - minutes(5))';
    Dem = on_grid(tDem, Dem, C.t);   En  = on_grid(tEn,  En,  C.t);
    Ren = on_grid(tRen, Ren, C.t);   Sto = on_grid(tSto, Sto, C.t);

    C.PLhat = Dem(:, 1);                       % day-ahead demand forecast [MW]
    C.PL    = Dem(:, 2);                       % actual demand [MW]
    C.PT    = sum(En(:, 1:8), 2);              % conventional fleet [MW]
    C.PS    = En(:, 9);                        % solar fleet (photovoltaic) [MW]
    C.PW    = En(:, 10);                       % wind fleet [MW]
    C.PB    = Sto(:, 1) + Sto(:, 2) + Ren;     % storage fleet, signed [MW]
    save(cacheFile, '-struct', 'C');
end
t = C.t;  PL = C.PL;  PLhat = C.PLhat;
PT = C.PT;  PB = C.PB;  PW = C.PW;  PS = C.PS;

%% --------------- 2. HYBRID MODE: OUTPUTS FROM PRESCRIBED SHARES ----------
rng(P.seed);
isHybrid = strcmpi(P.mode, 'hybrid');
if isHybrid
    [PT, PB, PW, PS] = synthesize(PL, PLhat, PB, PW, PS, P);
    betaN = sum(P.R(1:3));                                 % night-time composite response
    betaD = sum(P.R);                                      % day-time composite response
    rTrue = P.R / betaN;                                   % prescribed r_T r_B r_W r_S
    sTrue = [P.R(1) / betaN, P.R(2) / betaN, P.R(2) / betaD];  % prescribed Stage-1 shares
else
    betaN = NaN;  rTrue = nan(1, 4);  sTrue = nan(1, 3);
end

%% ---------------------- 3. VALID SAMPLES AND WINDOW ----------------------
miss = isnan(PL + PLhat + PT + PB + PW + PS);              % missing data
bal  = PT + PB + PW + PS - PL;                             % balance residual [MW]
ok   = ~miss & abs(bal) <= P.balThr;                       % valid 5-min samples

nd = numel(t) / 288;                                       % number of days on the grid
dz = t(1:288:end);  dz.TimeZone = 'Asia/Jerusalem';        % local midnight of each day
clockChange = isdst(dz) ~= isdst(dz + caldays(1));         % daylight-saving switch
goodDay = (sum(reshape(miss, 288, nd), 1)' <= 24) & ~clockChange;

sel = find(goodDay, P.nDays, 'last');                      % the most recent valid days
nSel = numel(sel);
inSel = false(nd, 1);  inSel(sel) = true;
inSelS = repelem(inSel, 288);                              % same flag per 5-min sample
ok = ok & inSelS;
span = ((sel(1) - 1) * 288 + 1 : sel(end) * 288)';         % samples from first to last day
balRemoved = 100 * sum(~miss(span) & inSelS(span) & abs(bal(span)) > P.balThr) ...
                 / sum(~miss(span) & inSelS(span));

%% ---------------- 4. INTERVAL AVERAGES, INCREMENTS AND SETS --------------
m      = P.tau / 5;                                        % samples per interval
perDay = 288 / m;                                          % intervals per day
avg  = @(x) mean(reshape(x(span), m, []), 1)';             % interval average, eq. (5)
prev = @(x) [NaN; x(1:end-1)];                             % value in the preceding interval
okI  = all(reshape(ok(span), m, []), 1)';                  % interval with valid samples only

PTi = avg(PT);  PBi = avg(PB);  PSi = avg(PS);
eLi = avg(PL) - avg(PLhat);                                % load forecast error e_L
W.dE  = eLi - prev(eLi);                                   % regressor  de_L[k]
W.dPT = PTi - prev(PTi);                                   % conventional increment
W.dPB = PBi - prev(PBi);                                   % storage increment
vInc  = okI & [false; okI(1:end-1)];                       % valid increments

peak    = max(PSi(okI));                                   % solar peak in the window
isNight = PSi < P.nightMW        & prev(PSi) < P.nightMW;
isDay   = PSi > P.dayFrac * peak & prev(PSi) > P.dayFrac * peak;
isPos   = PBi > 0                & prev(PBi) > 0;          % storage discharging
W.idxN  = find(vInc & isNight & isPos);                    % night set N
W.idxD  = find(vInc & isDay   & isPos);                    % day set D

dayNo   = zeros(nd, 1);  dayNo(sel) = 1:nSel;              % day number inside the window
W.dayOf = repelem(dayNo(sel(1):sel(end)), perDay);         % ... for every interval
W.nSel  = nSel;

%% ------------- 5. THREE-STAGE ESTIMATE WITH DAY BOOTSTRAP ----------------
fprintf('Estimating on %d days with %d bootstrap resamples ...\n', nSel, P.nBoot);
[est, ci, piHat, epsTol, sup, idxN, idxD] = run_window(W, nSel, P.nBoot, P);

% Stage 3 is a ratio of two storage shares: both must be clearly positive
stage3Valid = ci(1, 2) > 0 && ci(1, 4) > 0;

%% ---------------------------- 6. WINDOW SWEEP ----------------------------
win = unique([P.windows(P.windows < nSel), nSel]);         % window lengths [days]
sweepEst = nan(numel(win), 5);  sweepLo = sweepEst;  sweepHi = sweepEst;
for i = 1:numel(win)
    if win(i) == nSel
        e = est;  c = ci;                                  % already computed
    else
        fprintf('Window sweep: %d days ...\n', win(i));
        [e, c] = run_window(W, win(i), P.nBootSweep, P);
    end
    sweepEst(i, :) = e;  sweepLo(i, :) = c(1, :);  sweepHi(i, :) = c(2, :);
end

%% ------------------------------ 7. TABLES --------------------------------
k4 = [1 2 3 5];                                            % r_T r_B r_W r_S inside est
k3 = [1 2 4];                                              % s_T(N) s_B(N) s_B(D) inside est
rHat = est(k4)';  rLo = ci(1, k4)';  rHi = ci(2, k4)';
if ~stage3Valid, rHat(4) = NaN;  rLo(4) = NaN;  rHi(4) = NaN; end

T1 = table({'Conventional (T)'; 'Storage (B)'; 'Wind (W)'; 'Solar (S)'}, ...
           rTrue', rHat, rLo, rHi, 100 * (rHat - rTrue') ./ abs(rTrue'), ...
           rHat * betaN, 2 * pi * rHat * betaN, ...
           'VariableNames', {'Fleet', 'r_prescribed', 'r_estimate', 'CI_low', 'CI_high', ...
                             'Error_percent', 'R_MWs_per_rad', 'R_MW_per_Hz'});
T2 = table({'Conventional, night'; 'Storage, night'; 'Storage, day'}, ...
           [numel(idxN); numel(idxN); numel(idxD)], piHat', epsTol', ...
           sTrue', est(k3)', ci(1, k3)', ci(2, k3)', ...
           'VariableNames', {'Stage1', 'Intervals', 'Support_fraction', 'Tolerance_MW', ...
                             'Share_prescribed', 'Share_estimate', 'CI_low', 'CI_high'});

fprintf('\nMode: %s.  Window: %s to %s (%d valid days)\n', lower(P.mode), ...
        char(t(span(1)), 'dd/MM/yyyy'), char(t(span(end)), 'dd/MM/yyyy'), nSel);
fprintf('Balance test removed %.1f %% of the samples\n', balRemoved);
fprintf('Valid increments: %d, night set N: %d, day set D: %d, solar peak: %.0f MW\n', ...
        sum(vInc), numel(idxN), numel(idxD), peak);
fprintf('Median |de_L|: %.1f MW on N, %.1f MW on D\n', ...
        median(abs(W.dE(idxN))), median(abs(W.dE(idxD))));
fprintf('\nTable 1. Normalised coefficients r_i = R_i / beta_N (95 %% bootstrap interval)\n');
disp(T1);
fprintf('Table 2. First stage (shares s_i = R_i / beta on each set)\n');
disp(T2);
if ~stage3Valid
    fprintf(['Solar coefficient not identified: the interval of a storage share includes\n' ...
             'zero, so the ratio s_B(N)/s_B(D) of Stage 3 is undefined (raw value %.3f).\n'], est(5));
end

%% ------------------------------ 8. FIGURES -------------------------------
Col.green  = [102 194 165] / 255;   % #66c2a5  ColorBrewer Set2
Col.orange = [252 141  98] / 255;   % #fc8d62
Col.blue   = [141 160 203] / 255;   % #8da0cb
Col.tan    = [229 196 148] / 255;   % #e5c494
Col.pale   = [253 205 172] / 255;   % #fdcdac  ColorBrewer Pastel2
Col.light  = [153 216 201] / 255;   % #99d8c9  ColorBrewer BuGn
Col.dark   = [ 44 162  95] / 255;   % #2ca25f

% Figure 1: the fully valid day closest to the middle of the window
fullDay = find(all(reshape(okI, perDay, []), 1));
F = gobjects(1, 5);
if ~isempty(fullDay)
    [~, i] = min(abs(fullDay - numel(okI) / perDay / 2));
    s1 = span(1) + (fullDay(i) - 1) * 288;                 % first sample of that day
    F(1) = fig_day(PL, PLhat, PT, PB, PW, PS, s1, m, Col);
end
F(2) = fig_stage1(W, idxN, idxD, sup, est(k3), epsTol, Col);
F(3) = fig_profile(W, vInc, perDay, P.tau, Col);
F(4) = fig_coefficients(rHat, rLo, rHi, rTrue', Col);
F(5) = fig_sweep(win, sweepEst(:, k4), sweepLo(:, k4), sweepHi(:, k4), rTrue, Col);

%% ------------------------------ 9. SAVE ----------------------------------
if P.saveOutput
    outDir = fullfile(dataDir, 'regcap_results');
    if ~isfolder(outDir), mkdir(outDir); end
    names = {'fig1_day_timeseries', 'fig2_stage1_ransac', 'fig3_excitation_sets', ...
             'fig4_coefficient_errors', 'fig5_window_convergence'};
    for j = 1:5
        if isgraphics(F(j))
            exportgraphics(F(j), fullfile(outDir, [names{j} '.pdf']), 'ContentType', 'vector');
        end
    end
    writetable(T1, fullfile(outDir, 'table1_coefficients.csv'));
    writetable(T2, fullfile(outDir, 'table2_stage1.csv'));
    fprintf('Figures and tables written to %s\n', outDir);
end

results.T1 = T1;                     results.T2 = T2;
results.est = est;                   results.ci = ci;
results.piHat = piHat;               results.epsTol = epsTol;
results.stage3Valid = stage3Valid;   results.window = [t(span(1)) t(span(end))];
results.sweep = struct('days', win, 'est', sweepEst, 'lo', sweepLo, 'hi', sweepHi);
results.P = P;
end

%% ====================== HYBRID MODE: SYNTHESIS ============================

function [PT, PB, PW, PS] = synthesize(PL, PLhat, PB0, PW0, PS0, P)
% Fleet outputs from eq. (4) with the prescribed coefficients P.R.
% PL, PLhat: published demand and day-ahead forecast. PB0, PW0, PS0: published
% storage, wind and photovoltaic outputs, used as shapes of the references.
n  = numel(PL);  nd = n / 288;
hourMean = @(x) repelem(mean(reshape(x, 12, []), 1, 'omitnan')', 12);

refS = PS0;  refW = PW0;                                   % available power
a     = exp(-5 / P.corrMin);                               % AR(1) factor per 5 min
intra = filter(sqrt(1 - a^2), [1 -a], P.sigIntra * randn(n, 1));   % intraday error
daily = repelem(P.sigDaily * randn(nd, 1), 288);           % daily clearness error
schS  = refS .* (1 + daily + intra);                       % solar schedule
schW  = hourMean(refW);                                    % wind schedule
schB  = hourMean(PB0);                                     % storage schedule = reference
rho   = P.sigRho * randn(n, 1);                            % clearing residual
schT  = PLhat + rho - schB - schW - schS;                  % conventional schedule, eq. (2)

eL   = PL - PLhat;                                         % load forecast error
eR   = (refW - schW) + (refS - schS);                      % renewable forecast error
mism = eL - eR - rho;                                      % mismatch of eq. (3)

onS  = refS >= P.nightMW;                                  % solar fleet produces
onB  = schB > 0;                                           % storage fleet discharges
beta = P.R(1) + P.R(3) + P.R(2) * onB + P.R(4) * onS;      % composite response

noise = @() P.sigMeter * randn(n, 1);                      % metering noise
PT = schT + P.R(1) ./ beta .* mism        + noise();
PB = schB + P.R(2) ./ beta .* mism .* onB + noise();
PW = refW + P.R(3) ./ beta .* mism        + noise();
PS = refS + P.R(4) ./ beta .* mism .* onS + noise() .* onS;
end

%% =========================== ESTIMATION ===================================

function [est, ci, piHat, epsTol, sup, iN, iD] = run_window(W, nUse, nBoot, P)
% Estimate on the nUse most recent days of the window, with a day bootstrap.
first = W.nSel - nUse + 1;                                 % first day that is used
iN = W.idxN(W.dayOf(W.idxN) >= first);
iD = W.idxD(W.dayOf(W.idxD) >= first);
[est, piHat, epsTol, sup] = estimate(W, iN, iD, P);
B = nan(nBoot, 5);
for b = 1:nBoot
    w = accumarray(randi([first W.nSel], nUse, 1), 1, [W.nSel 1]);   % times each day is drawn
    B(b, :) = estimate(W, repelem(iN, w(W.dayOf(iN))), repelem(iD, w(W.dayOf(iD))), P);
end
ci = [pct(B, 2.5); pct(B, 97.5)];                          % 95 % percentile intervals
end

function [est, piHat, epsTol, sup] = estimate(W, iN, iD, P)
% Stages 1-3 on the night intervals iN and the day intervals iD.
% est = [s_T(N), s_B(N), s_W(N), s_B(D), r_S]
piHat = nan(1, 3);  epsTol = nan(1, 3);  sup = cell(1, 3);
[sTN, piHat(1), epsTol(1), sup{1}] = stage1(W.dPT(iN), W.dE(iN), P);   % conventional, night
[sBN, piHat(2), epsTol(2), sup{2}] = stage1(W.dPB(iN), W.dE(iN), P);   % storage, night
[sBD, piHat(3), epsTol(3), sup{3}] = stage1(W.dPB(iD), W.dE(iD), P);   % storage, day
sWN = 1 - sTN - sBN;                                                   % Stage 2, eq. (9)
rS  = sBN / sBD - 1;                                                   % Stage 3, eq. (10)
est = [sTN, sBN, sWN, sBD, rS];
end

function [s, piHat, epsTol, S] = stage1(dP, dE, P)
% Stage 1: RANSAC for a line through the origin, dP = s*dE, eqs. (7)-(8).
%   s       least-squares share over the supporting set
%   piHat   supporting fraction
%   epsTol  final tolerance [MW]
%   S       logical supporting set (same size as dP)
n = numel(dP);
s = NaN;  piHat = NaN;  epsTol = NaN;  S = false(n, 1);
if n < 30, return; end

cand = find(abs(dE) >= median(abs(dE)));                 % excitation threshold e_exc
k0   = cand(randperm(numel(cand), min(P.K, numel(cand))));
b    = dP(k0) ./ dE(k0);                                 % candidate slopes b(k0)
res  = abs(dP' - b * dE');                               % |residual|, candidates x intervals

% candidate with the smallest piMin-quantile of the absolute residuals
rs = sort(res, 2);
q  = rs(:, max(1, ceil(P.piMin * n)));
[qBest, j] = min(q);
epsTol = 3 * qBest / (sqrt(2) * erfinv(P.piMin));        % Phi^-1((1+p)/2) = sqrt(2)*erfinv(p)

% refine the tolerance about the kept line until it stops changing
for it = 1:100
    epsNew = 3 * 1.4826 * median(res(j, res(j, :) <= epsTol));
    if abs(epsNew - epsTol) < 1e-9, break; end
    epsTol = epsNew;
end

% largest supporting set for this tolerance, then least squares over it
[~, j] = max(sum(res <= epsTol, 2));
S      = res(j, :)' <= epsTol;
s      = sum(dP(S) .* dE(S)) / sum(dE(S) .^ 2);          % eq. (8)
piHat  = mean(S);
end

function q = pct(X, p)
% p-th percentile of every column of X, ignoring NaN (no toolbox needed).
q = nan(1, size(X, 2));
for j = 1:size(X, 2)
    x = sort(X(~isnan(X(:, j)), j));
    if ~isempty(x), q(j) = x(max(1, ceil(p / 100 * numel(x)))); end
end
end

%% ============================= FIGURES ====================================

function style_axes(ax, xLab, yLab)
% Common style: grid, font size 30, LaTeX interpreter, mathematical minus signs.
grid(ax, 'on');  box(ax, 'on');
set(ax, 'FontSize', 30, 'FontName', 'Times New Roman', 'TickLabelInterpreter', 'latex');
xtickformat(ax, '$%g$');  ytickformat(ax, '$%g$');
xlabel(ax, xLab, 'Interpreter', 'latex');
ylabel(ax, yLab, 'Interpreter', 'latex');
end

function f = fig_day(PL, PLhat, PT, PB, PW, PS, s1, m, Col)
% Figure 1: one day. (a) fleet outputs and demand, (b) demand against its
% day-ahead forecast during the morning ramp, (c) load forecast error.
idx = (s1 : s1 + 287)';                                    % samples of the day
h   = (0:287)' / 12;                                       % time of day [h]
z   = h >= 5 & h <= 11;                                    % morning ramp
eL  = PL(idx) - PLhat(idx);
eLi = repelem(mean(reshape(eL, m, []), 1)', m);            % interval average of e_L
lw  = {'LineWidth', 2};
lg  = {'Interpreter', 'latex', 'FontSize', 24};

f = figure('Color', 'w', 'Position', [40 40 1800 1500]);
tiledlayout(f, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

ax = nexttile;  hold(ax, 'on');
plot(ax, h, PL(idx) / 1e3, 'k-', lw{:});
plot(ax, h, PT(idx) / 1e3, '-', 'Color', Col.blue, lw{:});
plot(ax, h, PS(idx) / 1e3, '-', 'Color', Col.orange, lw{:});
plot(ax, h, PB(idx) / 1e3, '-', 'Color', Col.green, lw{:});
plot(ax, h, PW(idx) / 1e3, '-', 'Color', Col.tan, lw{:});
xlim(ax, [0 24]);  xticks(ax, 0:3:24);
style_axes(ax, '', 'Power [GW]');
legend(ax, {'$P_L$', '$P_T$', '$P_S$', '$P_B$', '$P_W$'}, lg{:}, ...
       'Orientation', 'horizontal', 'Location', 'northoutside');

ax = nexttile;  hold(ax, 'on');
fill(ax, [h(z); flipud(h(z))], [PL(idx(z)); flipud(PLhat(idx(z)))] / 1e3, Col.pale, ...
     'EdgeColor', 'none');
plot(ax, h(z), PL(idx(z)) / 1e3, 'k-', lw{:});
stairs(ax, h(z), PLhat(idx(z)) / 1e3, '-', 'Color', Col.blue, lw{:});
xlim(ax, [5 11]);
style_axes(ax, '', 'Power [GW]');
legend(ax, {'$e_L$', '$P_L$', '$\widehat{P}_L$'}, lg{:}, 'Location', 'northwest');

ax = nexttile;  hold(ax, 'on');
plot(ax, h(z), eL(z), '-', 'Color', Col.light, lw{:});
stairs(ax, h(z), eLi(z), '-', 'Color', Col.dark, lw{:});
xlim(ax, [5 11]);
style_axes(ax, 'Time of day [h]', '$e_L$ [MW]');
legend(ax, {'$e_L$', '$\bar{e}_L[k]$'}, lg{:}, 'Location', 'northwest');
end

function f = fig_stage1(W, iN, iD, sup, s, epsTol, Col)
% Figure 2: first stage. Increments against de_L, supporting set, fit and
% tolerance band for the conventional fleet on N and the storage fleet on N, D.
x  = {W.dE(iN), W.dE(iN), W.dE(iD)};
y  = {W.dPT(iN), W.dPB(iN), W.dPB(iD)};
yl = {'$\Delta P_T$ [MW], night', '$\Delta P_B$ [MW], night', '$\Delta P_B$ [MW], day'};

f = figure('Color', 'w', 'Position', [40 40 2400 850]);
tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for j = 1:3
    ax = nexttile;  hold(ax, 'on');
    if isempty(x{j}) || ~any(sup{j}), style_axes(ax, '$\Delta e_L$ [MW]', yl{j});  continue; end
    S  = sup{j};
    xr = max(abs(x{j})) * [-1 1];
    plot(ax, x{j}(~S), y{j}(~S), 'x', 'Color', Col.orange, 'MarkerSize', 8, 'LineWidth', 1);
    plot(ax, x{j}(S),  y{j}(S),  'o', 'Color', Col.green, 'MarkerFaceColor', Col.green, ...
         'MarkerSize', 8);
    plot(ax, xr, s(j) * xr, 'k-', 'LineWidth', 2);
    plot(ax, xr, s(j) * xr + epsTol(j), '--', 'Color', Col.blue, 'LineWidth', 2);
    plot(ax, xr, s(j) * xr - epsTol(j), '--', 'Color', Col.blue, 'LineWidth', 2, ...
         'HandleVisibility', 'off');
    xlim(ax, xr);
    style_axes(ax, '$\Delta e_L$ [MW]', yl{j});
    if j == 1
        legend(ax, {'outside $\widehat{\mathcal{S}}$', '$\widehat{\mathcal{S}}$', 'fit (8)', ...
               '$\pm\varepsilon$'}, 'Interpreter', 'latex', 'FontSize', 24, 'Location', 'northwest');
    end
end
end

function f = fig_profile(W, vInc, perDay, tau, Col)
% Figure 3: (a) daily profile of the regressor, averaged over the days of the
% window; (b) share of days on which each interval belongs to the sets N, D.
nI   = numel(W.dE);
slot = mod((0:nI-1)', perDay) + 1;                         % position of the interval in its day
h    = (0:perDay-1)' * tau / 60;                           % start of the interval [h]
prof = accumarray(slot(vInc), W.dE(vInc), [perDay 1], @mean, NaN);
fN   = accumarray(slot(W.idxN), 1, [perDay 1]) / W.nSel;
fD   = accumarray(slot(W.idxD), 1, [perDay 1]) / W.nSel;

f = figure('Color', 'w', 'Position', [40 40 1800 1150]);
tiledlayout(f, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

ax = nexttile;  hold(ax, 'on');
plot(ax, h, prof, '-o', 'Color', Col.dark, 'MarkerFaceColor', Col.dark, ...
     'LineWidth', 2, 'MarkerSize', 8);
xlim(ax, [0 24]);  xticks(ax, 0:3:24);
style_axes(ax, '', '$\langle \Delta e_L \rangle$ [MW]');

ax = nexttile;  hold(ax, 'on');
stairs(ax, h, fN, '-', 'Color', Col.blue, 'LineWidth', 2);
stairs(ax, h, fD, '-', 'Color', Col.orange, 'LineWidth', 2);
xlim(ax, [0 24]);  xticks(ax, 0:3:24);  ylim(ax, [0 1]);
style_axes(ax, 'Time of day [h]', 'Share of days');
legend(ax, {'$\mathcal{N}$', '$\mathcal{D}$'}, 'Interpreter', 'latex', 'FontSize', 24, ...
       'Location', 'north');
end

function f = fig_coefficients(rHat, rLo, rHi, rTrue, Col)
% Figure 4: estimation error of the four normalised coefficients with their
% 95 % intervals ('hybrid' mode), or the estimates themselves ('real' mode).
if all(isnan(rTrue))
    ref = zeros(4, 1);  yLab = '$\widehat{r}_i$';
else
    ref = rTrue;        yLab = '$\widehat{r}_i - r_i$';
end
f  = figure('Color', 'w', 'Position', [40 40 1200 850]);
ax = axes(f);  hold(ax, 'on');
plot(ax, [0.5 4.5], [0 0], 'k-', 'LineWidth', 2);
errorbar(ax, (1:4)', rHat - ref, rHat - rLo, rHi - rHat, 'o', 'Color', Col.dark, ...
         'MarkerFaceColor', Col.dark, 'LineWidth', 2, 'MarkerSize', 8, 'CapSize', 14);
xlim(ax, [0.5 4.5]);
style_axes(ax, 'Fleet', yLab);
set(ax, 'XTick', 1:4, 'XTickLabel', {'$T$', '$B$', '$W$', '$S$'});
end

function f = fig_sweep(win, E, Lo, Hi, rTrue, Col)
% Figure 5: estimates of the four coefficients against the window length,
% with 95 % bootstrap intervals and the prescribed values.
yl = {'$\widehat{r}_T$', '$\widehat{r}_B$', '$\widehat{r}_W$', '$\widehat{r}_S$'};
x  = win(:);
f  = figure('Color', 'w', 'Position', [40 40 2000 1300]);
tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for j = 1:4
    ax = nexttile;  hold(ax, 'on');
    g = isfinite(E(:, j)) & isfinite(Lo(:, j)) & isfinite(Hi(:, j));
    names = {'95\% interval', 'estimate'};
    fill(ax, [x(g); flipud(x(g))], [Lo(g, j); flipud(Hi(g, j))], Col.light, 'EdgeColor', 'none');
    plot(ax, x(g), E(g, j), '-o', 'Color', Col.dark, 'MarkerFaceColor', Col.dark, ...
         'LineWidth', 2, 'MarkerSize', 8);
    if isfinite(rTrue(j))
        plot(ax, x([1 end]), rTrue(j) * [1 1], 'k--', 'LineWidth', 2);
        names{end + 1} = 'prescribed'; %#ok<AGROW>
    end
    xlim(ax, [x(1) x(end)]);  xticks(ax, x);
    if j > 2, xLab = 'Estimation window [days]'; else, xLab = ''; end
    style_axes(ax, xLab, yl{j});
    if j == 1
        legend(ax, names, 'Interpreter', 'latex', 'FontSize', 24, 'Location', 'best');
    end
end
end

%% ============================ DATA IMPORT =================================

function file = find_file(dataDir, pattern)
% Full name of the single file in dataDir that matches the pattern.
d = dir(fullfile(dataDir, pattern));
if isempty(d), error('regcap_noga:file', 'No file matching %s in %s', pattern, dataDir); end
file = fullfile(dataDir, d(1).name);
end

function [t, X] = read_noga(file, cols)
% Read one NOGA export: time stamps t and the requested value columns X [MW].
fprintf('Reading %s ...\n', file);
opts = detectImportOptions(file, 'Range', 'A3', 'ReadVariableNames', false);
opts = setvartype(opts, cols, 'double');                 % text such as '-' becomes NaN
T    = readtable(file, opts);
t    = to_day(T.(1)) + seconds(300 * round(to_sec(T.(2)) / 300));   % nearest 5 min
X    = nan(height(T), numel(cols));
for j = 1:numel(cols), X(:, j) = to_num(T.(cols(j))); end
end

function d = to_day(x)
% Date column -> datetime at midnight.
if isnumeric(x), x = datetime(x, 'ConvertFrom', 'excel'); end
if ~isdatetime(x), x = datetime(string(x), 'InputFormat', 'dd/MM/yyyy'); end
d = dateshift(x, 'start', 'day');
d.TimeZone = '';
end

function s = to_sec(x)
% Time-of-day column -> seconds since midnight, whatever type MATLAB imported.
if isdatetime(x)
    s = seconds(timeofday(x));
elseif isduration(x)
    s = seconds(x);
elseif isnumeric(x)
    s = mod(x, 1) * 86400;                               % Excel fraction of a day
else
    x = string(x);                                       % text 'HH:MM:SS' or 'HH:MM'
    short = count(x, ':') == 1;
    x(short) = x(short) + ":00";
    s = seconds(duration(x, 'InputFormat', 'hh:mm:ss'));
end
end

function v = to_num(x)
% Value column -> double; non-numeric text becomes NaN.
if isnumeric(x), v = double(x); else, v = str2double(string(x)); end
end

function A = on_grid(t, X, tg)
% Place the rows of X, stamped t, on the regular time grid tg (NaN where absent).
A = nan(numel(tg), size(X, 2));
[tf, loc] = ismember(t, tg);
A(loc(tf), :) = X(tf, :);
end
