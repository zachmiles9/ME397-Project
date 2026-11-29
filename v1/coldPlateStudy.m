%% coldPlateStudy.m
% Liquid cold plate, first parametric study (ME 397 project).
% Bottom-side-cooled EV traction-inverter MOSFET: junction-to-coolant model.
%
% Three swept variables:
%   1) number of channels N_ch
%   2) hydraulic diameter D_h. The channel depth H is fixed, so D_h sets the
%      channel width w, and the perimeter follows.
%   3) TIM material between the package and the cold plate (4 classes)
%
% Model: cold_plate_pipeline.tex, Secs. 1 and 3-6.
%  - The loss model is OFF: q is fixed per device.
%  - Steady state.
%  - The design case is the LAST device along the flow (lowest h, warmest
%    coolant).
%  - T_j = T_in + q*R_eff, with R_eff = R_jc + R_TIM + R_1D + R_sp + R_conv + R_cal.
%
% Deliberate changes vs. the .tex. None of them changes the Sec. 9
% baseline, so the regression still applies.
%  C1  The plate width W_cp is fixed. The wall thickness is derived,
%      t_w = W_cp/N_ch - w, so adding channels does not also enlarge the
%      plate. (The .tex uses W_cp = N_ch*(w + t_w) with t_w fixed.)
%  C2  The last-device Nusselt number is continuous. In laminar flow,
%      Nu_N = max(S_N*1.95*Gz^(1/3), Nu_fd): S_N applies to the Leveque term,
%      and the result is floored at the fully developed value. That laminar
%      value is also used inside the transitional blend. The .tex rule (S
%      only on the laminar branch) makes h_N jump ~45 % at Re = 2300.
%  C3  Transitional friction is blended like Nu:
%      f = (1-g)*f_lam(2300) + g*f_turb(4000). The .tex rule "larger of the
%      two" steps dP up ~9 % at Re = 2300.
%  C4  Guards:
%      - infeasible walls (t_w < t_w,min) are skipped before the fin
%        calculation;
%      - low Gz, high velocity and coarse pitch are flagged;
%      - designs with dP > 50 kPa are greyed out in the plots.
%
% Conventions:
%  - [A] marks an assumed placeholder (as in the .tex Sec. 8).
%  - SI units inside the model; mm, kPa and degC only for printing and
%    plotting.
%
% Run from this folder:   >> coldPlateStudy
%  or headless:           matlab -batch "coldPlateStudy"
% Outputs: figures/*.png, results/*.csv, results/coldPlateStudy.mat
%
% To edit inputs:
%  - TIM vendor data: timLibrary() (bottom of this file).
%  - Baseline design: baselineInputs().
%  - Sweep ranges: Sec. 0.

clear; close all; clc;

%% 0) Settings ---------------------------------------------------------------
S.doRegression = true;    % compare the baseline with the .tex Sec. 9 table
S.doChecks     = true;    % limit, continuity and consistency checks
S.makeFigures  = true;
S.saveOutputs  = true;
S.regTol       = 0.005;   % regression tolerance, relative (0.5 %)

% Swept variables 1 and 2. Variable 3 (TIM) is the library in Sec. 1.
S.Nch    = 4:60;                                     % number of channels [-]
S.DhBase = 2*2e-3*5e-3/(2e-3 + 5e-3);                % .tex baseline 2 x 5 mm channel: D_h = 20/7 mm
S.Dh     = unique([logspace(log10(0.75e-3), log10(5e-3), 60), S.DhBase]);   % hydraulic diameter [m]

S.dPbudgets = [2 5 10 20]*1e3;   % pressure-drop budgets for the summary table [Pa]
S.dPmaxPlot = 50e3;              % [A] designs above this dP are greyed out in the plots [Pa]

S.here = fileparts(mfilename('fullpath'));
if isempty(S.here), S.here = pwd; end
S.figDir = fullfile(S.here, 'figures');
S.resDir = fullfile(S.here, 'results');

%% 1) Inputs -------------------------------------------------------------------
p0   = baselineInputs();                       % one design point: .tex Sec. 8 baseline
tim  = timLibrary();                           % TIM classes (variable 3)
nT   = height(tim);
iPad = find(tim.name == "Insulating pad");     % the library entry equal to the .tex baseline TIM

fprintf('Cold plate study: q = %g W per device, T_in = %g C, %g L/min, T_j,max = %g C\n', ...
    p0.q, p0.Tin, p0.Vdot*60000, p0.Tjmax);
fprintf('Fixed: plate %g x %g mm, channel depth H = %g mm, base t_b = %g mm, k_cp = %g W/m-K, N_dev = %d\n', ...
    p0.Wcp*1e3, p0.L*1e3, p0.H*1e3, p0.tb*1e3, p0.kcp, p0.Ndev);

%% 2) Regression against the .tex Sec. 9 table (baseline, q = 100 W) -------------
r0 = coldPlateModel(p0);
regTable = table();
if S.doRegression
    regTable = regressionCheck(r0, S.regTol);
end

%% 3) Model checks ---------------------------------------------------------------
if S.doChecks
    modelChecks(p0, r0);
end

%% 4) Sweep: TIM x N_ch x D_h ----------------------------------------------------
tic;
R = runSweep(S, p0, tim);
fprintf('\nSweep: %d geometries x %d TIMs; %d geometries feasible; %.2f s\n', ...
    numel(R.feasible), nT, nnz(R.feasible), toc);

% The sweep's baseline grid point must reproduce the regression point.
iNb = find(S.Nch == p0.Nch);
[~, iDb] = min(abs(S.Dh - S.DhBase));
assert(abs(R.Reff(iNb, iDb, iPad) - r0.Reff) <= 1e-9*r0.Reff, ...
    'coldPlateStudy:sweep', 'Sweep baseline point does not match the regression point.');

%% 5) Summary tables -------------------------------------------------------------
Summary = bestDesigns(S, R, tim, iNb, iDb);
printSummary(Summary, tim, R, p0);

%% 6) Figures --------------------------------------------------------------------
figs = gobjects(0);
if S.makeFigures
    C = vizStyle();
    figs(end+1) = plotGeometryMap(S, R, iPad, tim, p0, C);
    figs(end+1) = plotQmaxMaps(S, R, tim, p0, C);
    figs(end+1) = plotBreakdown(R, tim, p0, C, breakdownPicks(S, R, iNb, iDb));
    figs(end+1) = plotTradeoff(S, R, iPad, tim, p0, C);
end

%% 7) Save outputs ---------------------------------------------------------------
if S.saveOutputs
    if ~exist(S.resDir, 'dir'), mkdir(S.resDir); end
    if ~isempty(regTable)
        writetable(regTable, fullfile(S.resDir, 'regression_tex_sec9.csv'));
    end
    writetable(Summary, fullfile(S.resDir, 'best_designs.csv'));
    writetable(sweepTable(S, R, tim), fullfile(S.resDir, 'sweep_full.csv'));
    save(fullfile(S.resDir, 'coldPlateStudy.mat'), 'S', 'p0', 'tim', 'r0', 'R', 'Summary', 'regTable');
    if ~isempty(figs)
        if ~exist(S.figDir, 'dir'), mkdir(S.figDir); end
        names = ["fig1_geometry_map", "fig2_qmax_by_TIM", ...
                 "fig3_resistance_breakdown", "fig4_thermal_hydraulic_tradeoff"];
        for i = 1:numel(figs)
            exportgraphics(figs(i), fullfile(S.figDir, names(i) + ".png"), ...
                'Resolution', 200, 'BackgroundColor', C.surface);
        end
        fprintf('Saved %d figures to %s\n', numel(figs), S.figDir);
    end
    fprintf('Saved tables and .mat to %s\n', S.resDir);
end


%% ============================================================================
%  Inputs
%  ============================================================================

function p = baselineInputs()
% Baseline design point, .tex Sec. 8 (SI units). [A] = assumed placeholder.
% Device (datasheet)
p.Ld    = 10.2e-3;    % footprint length [m]
p.Wd    = 10.2e-3;    % footprint width [m] [A] square
p.Rjc   = 0.19;       % junction-to-case [K/W] (JESD51-14; includes die, attach, lead frame)
p.Tjmax = 175;        % [C] [A] confirm on the datasheet
% Operating point (loss model off)
p.q     = 100;        % heat per device [W]
p.Ndev  = 6;          % devices in a row along the flow [A]; design case = last device
% TIM. The baseline equals the "Insulating pad" library entry.
p.kTIM  = 3;          % [W/m-K] [A]
p.BLT   = 100e-6;     % bond-line thickness [m] [A]
p.RcTIM = 0;          % contact resistance, both faces [K-m^2/W]
% Cold plate (Al 6061-T6)
p.kcp   = 167;        % [W/m-K] [A] (Cu ~ 390)
p.tb    = 3e-3;       % base thickness between the TIM and the channels [m] [A]
p.L     = 150e-3;     % plate / channel length along the flow [m] [A]
p.Wcp   = 60e-3;      % plate width, FIXED (change C1) [m] [A] = 20*(2 + 1) mm baseline
p.H     = 5e-3;       % channel depth, FIXED [m] [A]
p.twMin = 0.5e-3;     % minimum wall between channels [m] [A] (machining)
% Channels (swept)
p.Nch   = 20;         % [A]
p.w     = 2e-3;       % channel width [m] [A]  -> D_h = 2wH/(w + H) = 2.857 mm
% Coolant: 50/50 water-ethylene glycol (NREL). The .tex Sec. 1 says
% properties at T_in = 65 C; the Sec. 8 values below are quoted at 70 C.
p.Tin   = 65;         % plate inlet temperature [C]
p.Vdot  = 10/60000;   % total flow [m^3/s] (10 L/min)
p.rho   = 1038;       % [kg/m^3]
p.kf    = 0.42;       % [W/m-K]
p.cp    = 3494;       % [J/kg-K]
p.mu    = 1.26e-3;    % [Pa-s]
% Hydraulics
p.Kminor  = 1.5;      % lumped minor-loss coefficient (manifolds, bends) [A]
p.etaPump = 0.5;      % pump efficiency [A]
% Model options and flag thresholds
p.levequeShape = false;   % optional (fRe/16)^(1/3) shape factor on the Leveque term (.tex Sec. 4)
p.uMax     = 3;           % [A] flag channel velocities above this [m/s] (erosion, noise)
p.pitchMax = 5e-3;        % [A] flag pitch above ~half the device size (smeared-fin h_eff questionable) [m]
end

function tim = timLibrary()
% TIM classes for variable 3. The k and BLT values are PLACEHOLDERS [A],
% chosen inside the .tex Sec. 3.2 class ranges.
% Replace them with vendor thermal impedance at the actual clamping
% pressure. With Rc = 0, the datasheet impedance is assumed to include both
% contacts.
% The high-side case pad sits at DC+, so against a grounded cold plate the
% TIM must be a rated insulator unless isolation is provided elsewhere.
% "Insulating pad" = the .tex baseline TIM. That is the best case for a pad;
% a typical pad (2 W/m-K, 200 um, 0.1 K-cm^2/W) is ~1.06 K/W.
name  = ["Thermal grease"; "Phase-change"; "Insulating pad"; "Gap filler"];
short = ["Grease"; "PCM"; "Pad"; "Gap filler"];
k     = [3; 4; 3; 5];                  % [W/m-K]
BLT   = [50; 100; 100; 500]*1e-6;      % [m]
Rc    = [0; 0; 0; 0];                  % [K-m^2/W]
insul = [false; false; true; true];    % rated HV insulator?
tim = table(name, short, k, BLT, Rc, insul);
end


%% ============================================================================
%  Model (one design point)
%  ============================================================================

function r = coldPlateModel(p)
% Junction-to-coolant network for ONE design point (the last device in the flow).
% Returns every intermediate value, plus feasibility and flags.
g = channelGeometry(p);
r = g;
if ~g.feasible, return; end              % C4: no fin calculation for t_w < t_w,min

c  = channelFlowNu(p, g);                % Re, regime, Nu, h (plate mean and last device)
fn = finEfficiency(p, g, c.hN);          % walls as fins at the last device's h
hd = pressureDrop(p, g, c);
th = thermalStack(p, g, c, fn.heff);
r  = mergeStructs(r, c, fn, hd, th);

r.Tj    = p.Tin + p.q*r.Reff;            % junction temperature [C]
r.qmax  = (p.Tjmax - p.Tin)/r.Reff;      % heat per device that puts T_j at T_j,max [W]
r.TmN   = p.Tin + p.q*r.Rcal;            % bulk coolant at the last device [C]
r.Tout  = r.TmN + 0.5*p.q/(c.mdot*p.cp); % plate outlet [C]

% Plate-level check value (.tex Sec. 4): uniform heating, mean h, total plate heat
fBar      = finEfficiency(p, g, c.hbar);
r.hEffBar = fBar.heff;
r.NTU     = fBar.heff*p.Wcp*p.L/(c.mdot*p.cp);
r.Rplate  = 1/(c.mdot*p.cp*(1 - exp(-r.NTU)));

% Flags (C4)
r.flagLowGz  = c.regimeCode == 1 && c.Gz < 100;   % Leveque less accurate below Gz ~ 100
r.flagThDev  = c.regimeCode == 1 && p.L > c.Lt;   % laminar flow thermally developed
r.flagHighU  = c.u > p.uMax;
r.flagCoarse = g.pitch > p.pitchMax;
end

function g = channelGeometry(p)
% N_ch rectangular channels w x H across a plate of FIXED width W_cp (C1).
g.Nch   = p.Nch;
g.w     = p.w;
g.H     = p.H;
g.Ac    = p.w*p.H;                        % flow area of one channel [m^2]
g.P     = 2*(p.w + p.H);                  % wetted perimeter of one channel [m]
g.Dh    = 4*g.Ac/g.P;                     % hydraulic diameter [m]
g.epsCh = min(p.w, p.H)/max(p.w, p.H);    % aspect ratio (<= 1)
g.pitch = p.Wcp/p.Nch;                    % channel pitch [m]
g.tw    = g.pitch - p.w;                  % wall (fin) thickness [m]
g.feasible = g.tw >= p.twMin - 1e-12;
g.Asrc  = p.Ld*p.Wd;                      % device footprint = TIM area [m^2]
g.Ap    = p.Wcp*p.L/p.Ndev;               % plate area owned by one device [m^2]
end

function c = channelFlowNu(p, g)
% Flow, regime and mean Nusselt numbers (.tex Sec. 4), with change C2.
c.mdot = p.rho*p.Vdot;                    % [kg/s]
c.u    = p.Vdot/(p.Nch*g.Ac);             % mean channel velocity [m/s]
c.Re   = 4*c.mdot/(p.mu*p.Nch*g.P);       % = rho*u*D_h/mu
c.Pr   = p.mu*p.cp/p.kf;
c.Gz   = g.Dh*c.Re*c.Pr/p.L;              % Graetz number
c.NuFd = nuFd(g.epsCh);                   % fully developed laminar, Shah & London (H1)
c.SN   = positionFactor(p.Ndev, p.Ndev);  % last device, local h ~ x^(-1/3)
if p.levequeShape
    shape = (fReDh(g.epsCh)/16)^(1/3);
else
    shape = 1;
end
ReL = 2300;  ReT = 4000;
if c.Re < ReL
    c.regimeCode = 1;  c.gamma = 0;
    c.Lh = 0.05*c.Re*g.Dh;  c.Lt = c.Lh*c.Pr;          % laminar entry lengths
    [c.NuMean, c.NuDev] = nuLaminar(c.Re, c.Pr, g.Dh, p.L, c.NuFd, c.SN, shape);
elseif c.Re < ReT
    c.regimeCode = 2;  c.gamma = (c.Re - ReL)/(ReT - ReL);
    c.Lh = 10*g.Dh;  c.Lt = 10*g.Dh;
    [NmL, NdL] = nuLaminar(ReL, c.Pr, g.Dh, p.L, c.NuFd, c.SN, shape);
    NuT = nuGnielinski(ReT, c.Pr, g.Dh, p.L);
    c.NuMean = (1 - c.gamma)*NmL + c.gamma*NuT;         % Gnielinski (2013) blend
    c.NuDev  = (1 - c.gamma)*NdL + c.gamma*NuT;         % C2
else
    c.regimeCode = 3;  c.gamma = 1;
    c.Lh = 10*g.Dh;  c.Lt = 10*g.Dh;
    c.NuMean = nuGnielinski(c.Re, c.Pr, g.Dh, p.L);
    c.NuDev  = c.NuMean;                                % .tex: S = 1 outside the laminar branch
end
c.S    = c.NuDev/c.NuMean;                % effective position factor
c.hbar = c.NuMean*p.kf/g.Dh;              % plate-mean h on the wetted surface [W/m^2-K]
c.hN   = c.NuDev*p.kf/g.Dh;               % h at the last device [W/m^2-K]
end

function [NuMean, NuDev] = nuLaminar(Re, Pr, Dh, L, NuFd, SN, shape)
% Mean laminar Nu (D_h basis, uniform wall flux): Leveque, floored at fully developed.
NuLev  = 1.95*(Dh*Re*Pr/L)^(1/3)*shape;
NuMean = max(NuLev, NuFd);                % plate mean (.tex)
NuDev  = max(SN*NuLev, NuFd);             % last device (C2): local value floored at Nu_fd
end

function Nu = nuGnielinski(Re, Pr, Dh, L)
% Mean turbulent Nu, Gnielinski (1976), smooth duct, with entrance factor.
% From nuGnielinski in GUI 11_4_26/calcHTC.m, plus the entrance factor.
f  = (0.790*log(Re) - 1.64)^-2;           % Darcy
Nu = (f/8)*(Re - 1000)*Pr/(1 + 12.7*sqrt(f/8)*(Pr^(2/3) - 1))*(1 + (Dh/L)^(2/3));
end

function Nu = nuFd(e)
% Fully developed laminar Nu, rectangular duct, H1 condition (Shah & London 1978).
Nu = 8.235*(1 - 2.0421*e + 3.0853*e^2 - 2.4765*e^3 + 1.0578*e^4 - 0.1861*e^5);
end

function fRe = fReDh(e)
% Fully developed laminar Fanning fRe on the D_h basis, rectangular duct (Shah & London).
fRe = 24*(1 - 1.3553*e + 1.9467*e^2 - 1.7012*e^3 + 0.9564*e^4 - 0.2537*e^5);
end

function S = positionFactor(i, Ndev)
% Mean h over device i of Ndev equal segments, relative to the plate mean, for h ~ x^(-1/3).
x1 = (i - 1)/Ndev;  x2 = i/Ndev;          % segment ends in units of L
S  = (x2^(2/3) - x1^(2/3))/(x2 - x1);
end

function fn = finEfficiency(p, g, h)
% Channel walls as straight fins, adiabatic tip at the lid (lid area neglected; conservative).
fn.mf   = sqrt(2*h/(p.kcp*g.tw));
fn.etaF = tanh(fn.mf*g.H)/(fn.mf*g.H);
fn.heff = h*(g.w + 2*fn.etaF*g.H)/(g.w + g.tw);   % convection per unit base footprint
end

function hd = pressureDrop(p, g, c)
% Channel friction (Fanning) plus lumped minor losses (.tex Sec. 5), with change C3.
fTurb = @(Re) (0.790*log(Re) - 1.64)^-2/4;        % Fanning = Darcy/4
switch c.regimeCode
    case 1, hd.fApp = fAppLaminar(c.Re, g, p.L);
    case 2, hd.fApp = (1 - c.gamma)*fAppLaminar(2300, g, p.L) + c.gamma*fTurb(4000);
    case 3, hd.fApp = fTurb(c.Re);
end
qdyn       = p.rho*c.u^2/2;
hd.dPch    = 4*hd.fApp*(p.L/g.Dh)*qdyn;           % channel friction [Pa]
hd.dPminor = p.Kminor*qdyn;                        % minor losses [Pa]
hd.dP      = hd.dPch + hd.dPminor;
hd.VdP     = p.Vdot*hd.dP;                         % ideal hydraulic power [W]
hd.Ppump   = hd.VdP/p.etaPump;                     % pump power [W]
end

function f = fAppLaminar(ReDh, g, L)
% Apparent Fanning friction factor, developing laminar flow
% (Muzychka & Yovanovich 2004, sqrt(A) basis).
sqA = sqrt(g.Ac);
ReA = ReDh*sqA/g.Dh;                       % Re on the sqrt(A) basis
zp  = L/(sqA*ReA);
f   = sqrt(fReSqrtA(g.epsCh)^2 + (3.44/sqrt(zp))^2)/ReA;
end

function fRe = fReSqrtA(e)
% Fully developed fRe on the sqrt(A) basis, rectangular duct (Muzychka & Yovanovich).
fRe = 12/(sqrt(e)*(1 + e)*(1 - 192*e/pi^5*tanh(pi/(2*e))));
end

function th = thermalStack(p, g, c, heff)
% Conduction stack + convection + caloric resistance (.tex Secs. 1, 3, 4).
th.Rjc   = p.Rjc;
th.Rtim  = p.BLT/(p.kTIM*g.Asrc) + p.RcTIM/g.Asrc;          % A_TIM = device footprint
sp       = spreadingLee(heff, p.kcp, sqrt(g.Asrc/pi), sqrt(g.Ap/pi), p.tb);
th.Rsp   = sp.Rsp;  th.Bi = sp.Bi;  th.Phi = sp.Phi;
th.R1D   = p.tb/(p.kcp*g.Ap);                                % 1D term on the plate area
th.Rconv = 1/(heff*g.Ap);
th.Rcal  = (p.Ndev - 0.5)/(c.mdot*p.cp);                     % last device, equal q per device
th.Reff  = th.Rjc + th.Rtim + th.R1D + th.Rsp + th.Rconv + th.Rcal;
th.phiTIM = th.Rtim/th.Reff;                                 % TIM share (Objective 2)
end

function sp = spreadingLee(h, k, r1, r2, t)
% Lee et al. (1995) constriction/spreading resistance, centre (maximum) value.
% Same formula as calcRsp in GUI 11_10_26/calcThermResis.m. Here:
%   r1 = source radius, r2 = plate radius (equal-area circles),
%   t  = base thickness, h = h_eff.
% (calcRsp named the radius ratio "eps", which shadows a MATLAB built-in.)
sp.ratio  = r1/r2;
sp.tau    = t/r2;
sp.lambda = pi + 1/(sqrt(pi)*sp.ratio);
sp.Bi     = h*r2/k;
x         = sp.lambda/sp.Bi;
sp.Phi    = (tanh(sp.lambda*sp.tau) + x)/(1 + x*tanh(sp.lambda*sp.tau));
sp.Rsp    = (1 - sp.ratio)*sp.Phi/(pi*k*r1);
end


%% ============================================================================
%  Regression and checks
%  ============================================================================

function T = regressionCheck(r, tol)
% Compare the baseline result with the .tex Sec. 9 table; error() on any miss.
ref = { ...
    "Re",                   r.Re,       1962
    "Pr",                   r.Pr,       10.48
    "Gz",                   r.Gz,       392
    "L_h [m]",              r.Lh,       0.280
    "L_t [m]",              r.Lt,       2.94
    "Nu_fd",                r.NuFd,     4.48
    "Nu_lam (plate mean)",  r.NuMean,   14.3
    "h_bar [W/m2K]",        r.hbar,     2097
    "S_6",                  r.SN,       0.687
    "h_6 [W/m2K]",          r.hN,       1440
    "eta_f (at h_6)",       r.etaF,     0.877
    "h_eff,6 [W/m2K]",      r.heff,     5170
    "A_p [cm2]",            r.Ap*1e4,   15.0
    "Bi",                   r.Bi,       0.677
    "Phi",                  r.Phi,      1.44
    "R_1D [K/W]",           r.R1D,      0.0120
    "R_sp [K/W]",           r.Rsp,      0.352
    "R_TIM [K/W]",          r.Rtim,     0.320
    "R_conv [K/W]",         r.Rconv,    0.129
    "R_cal [K/W]",          r.Rcal,     0.0091
    "R_eff [K/W]",          r.Reff,     1.012
    "T_j at 100 W [C]",     r.Tj,       166.2
    "phi_TIM",              r.phiTIM,   0.317
    "R_plate [K/W]",        r.Rplate,   0.0162
    "dP_ch [Pa]",           r.dPch,     1028
    "dP_minor [Pa]",        r.dPminor,  541
    "ideal Vdot*dP [W]",    r.VdP,      0.261};
quantity = string(ref(:,1));
model    = cell2mat(ref(:,2));
tex      = cell2mat(ref(:,3));
errPct   = 100*(model - tex)./tex;
pass     = abs(errPct) <= 100*tol;
T = table(quantity, model, tex, errPct, pass);

fprintf('\n=== Regression vs. cold_plate_pipeline.tex Sec. 9 (tolerance %.1f %%) ===\n', 100*tol);
fprintf('  %-22s %12s %12s %9s\n', 'quantity', 'model', '.tex', 'err [%]');
for i = 1:height(T)
    mark = "";
    if ~T.pass(i), mark = "   <-- FAIL"; end
    fprintf('  %-22s %12.5g %12.5g %+9.3f%s\n', T.quantity(i), T.model(i), T.tex(i), T.errPct(i), mark);
end
if all(pass)
    fprintf('  PASS: all %d quantities within %.1f %% (largest |err| = %.2f %%).\n', ...
        height(T), 100*tol, max(abs(errPct)));
else
    error('coldPlateStudy:regression', '%d of %d regression quantities are outside %.1f %%.', ...
        nnz(~pass), height(T), 100*tol);
end
end

function modelChecks(p0, r0)
% Limit, continuity and consistency checks; error() if any fails.
fprintf('\n=== Model checks ===\n');
ok = true;

% (a) Lee limits (.tex Sec. 3.3)
r1 = sqrt(r0.Asrc/pi);  r2 = sqrt(r0.Ap/pi);
hi = spreadingLee(1e8*p0.kcp/r2,  p0.kcp, r1, r2, p0.tb);    % Bi = 1e8
lo = spreadingLee(1e-8*p0.kcp/r2, p0.kcp, r1, r2, p0.tb);    % Bi = 1e-8
lt = hi.lambda*hi.tau;
ok = checkLine('Lee, Bi -> inf gives Phi = tanh(lambda*tau)', abs(hi.Phi/tanh(lt) - 1), 1e-6) && ok;
ok = checkLine('Lee, Bi -> 0 gives Phi = coth(lambda*tau)',   abs(lo.Phi*tanh(lt) - 1), 1e-6) && ok;
fprintf('  spreading floor at h_eff -> inf: R_1D + R_sp = %.3f K/W (baseline %.3f)\n', ...
    r0.R1D + hi.Rsp, r0.R1D + r0.Rsp);

% (b) Duct limits
ok = checkLine('Nu_fd, square duct = 3.61',            abs(nuFd(1)/3.61 - 1),       0.005) && ok;
ok = checkLine('Nu_fd, parallel plates = 8.235',       abs(nuFd(0)/8.235 - 1),      1e-9)  && ok;
ok = checkLine('fRe (sqrt A), square duct = 14.23 (M-Y fit)', abs(fReSqrtA(1)/14.227 - 1), 0.01) && ok;

% (c) Continuity across the regime boundaries (changes C2, C3)
for chk = [20 2300; 8 4000]'
    N = chk(1);  ReB = chk(2);
    DhB = DhAtRe(p0, N, ReB);
    a = evalGeom(p0, N, DhB*(1 + 1e-4));     % just below ReB (wider channel)
    b = evalGeom(p0, N, DhB*(1 - 1e-4));     % just above ReB
    step = max(abs([b.heff/a.heff, b.dP/a.dP, b.Reff/a.Reff] - 1));
    ok = checkLine(sprintf('continuity at Re = %d (N = %d, D_h = %.2f mm): max step', ReB, N, DhB*1e3), ...
        step, 0.02) && ok;
end

% (d) Energy balance and plate-level consistency
ok = checkLine('energy balance: mdot*cp*(T_out - T_in) = N_dev*q', ...
    abs(r0.mdot*p0.cp*(r0.Tout - p0.Tin)/(p0.Ndev*p0.q) - 1), 1e-9) && ok;
Rapprox = 1/(r0.hEffBar*p0.Wcp*p0.L) + 1/(2*r0.mdot*p0.cp);
ok = checkLine('R_plate vs. its small-NTU approximation', abs(r0.Rplate/Rapprox - 1), 0.01) && ok;

% (e) Independent spot check (separate hand calculation): N = 30, w = 1 mm, t_w = 1 mm
s = evalWidth(p0, 30, 1e-3);
Rcp = s.R1D + s.Rsp + s.Rconv + s.Rcal;
ok = checkLine('spot check N = 30, w = 1 mm: R_1D+R_sp+R_conv+R_cal = 0.425 K/W', abs(Rcp/0.425 - 1), 0.01) && ok;
ok = checkLine('spot check N = 30, w = 1 mm: dP = 4.55 kPa', abs(s.dP/4550 - 1), 0.01) && ok;

if ok
    fprintf('  PASS: all model checks.\n');
else
    error('coldPlateStudy:checks', 'One or more model checks failed (see above).');
end
end

function ok = checkLine(name, err, tol)
ok = err <= tol;
if ok, verdict = "pass"; else, verdict = "FAIL"; end
fprintf('  %-66s %9.2e  (tol %.0e)  %s\n', name, err, tol, verdict);
end

function Dh = DhAtRe(p, N, Re)
% D_h (at fixed depth H) that puts the flow exactly at Re for N channels.
P  = 4*p.rho*p.Vdot/(p.mu*N*Re);
w  = P/2 - p.H;
Dh = 4*w*p.H/P;
end

function r = evalGeom(p, N, Dh)
p.Nch = N;  p.w = widthFromDh(Dh, p.H);
r = coldPlateModel(p);
end

function r = evalWidth(p, N, w)
p.Nch = N;  p.w = w;
r = coldPlateModel(p);
end

function w = widthFromDh(Dh, H)
% Channel width giving hydraulic diameter Dh at fixed depth H: Dh = 2wH/(w + H), valid for Dh < 2H.
w = Dh.*H./(2*H - Dh);
end


%% ============================================================================
%  Sweep and tables
%  ============================================================================

function R = runSweep(S, p0, tim)
% Evaluate every TIM x N_ch x D_h point. Arrays are [N_ch, D_h, TIM]; NaN = infeasible.
nN = numel(S.Nch);  nD = numel(S.Dh);  nT = height(tim);
F = ["Reff","Tj","qmax","phiTIM","Rtim","R1D","Rsp","Rconv","Rcal", ...
     "Re","regimeCode","Gz","u","S","hN","heff","etaF","dPch","dP","VdP","Ppump", ...
     "w","tw","P","epsCh","Bi"];
G = ["feasible","flagLowGz","flagThDev","flagHighU","flagCoarse"];   % geometry-only (TIM-independent)
for f = F, R.(f) = NaN(nN, nD, nT); end
for f = G, R.(f) = false(nN, nD); end
for iT = 1:nT
    p = p0;
    p.kTIM = tim.k(iT);  p.BLT = tim.BLT(iT);  p.RcTIM = tim.Rc(iT);
    for iN = 1:nN
        p.Nch = S.Nch(iN);
        for iD = 1:nD
            p.w = widthFromDh(S.Dh(iD), p.H);
            r = coldPlateModel(p);
            if ~r.feasible, continue; end
            for f = F, R.(f)(iN, iD, iT) = r.(f); end
            if iT == 1
                for f = G, R.(f)(iN, iD) = r.(f); end
            end
        end
    end
end
end

function T = bestDesigns(S, R, tim, iNb, iDb)
% For each TIM: the .tex baseline geometry, and the lowest-T_j feasible
% geometry under each pressure-drop budget.
rows = struct([]);
for iT = 1:height(tim)
    for b = [NaN, S.dPbudgets]
        if isnan(b)
            iN = iNb;  iD = iDb;  label = "baseline (.tex)";
        else
            Tj = R.Tj(:,:,iT);
            Tj(~R.feasible | R.dP(:,:,iT) > b) = NaN;
            [TjMin, idx] = min(Tj(:));
            if isnan(TjMin), continue; end            % no feasible design under this budget
            [iN, iD] = ind2sub(size(Tj), idx);
            label = sprintf("best, dP <= %g kPa", b/1e3);
        end
        k = numel(rows) + 1;
        rows(k).TIM          = tim.name(iT);
        rows(k).insulating   = tim.insul(iT);
        rows(k).design       = label;
        rows(k).N_ch         = S.Nch(iN);
        rows(k).Dh_mm        = S.Dh(iD)*1e3;
        rows(k).w_mm         = R.w(iN,iD,iT)*1e3;
        rows(k).tw_mm        = R.tw(iN,iD,iT)*1e3;
        rows(k).Re           = R.Re(iN,iD,iT);
        rows(k).regime       = regimeName(R.regimeCode(iN,iD,iT));
        rows(k).u_m_s        = R.u(iN,iD,iT);
        rows(k).dP_kPa       = R.dP(iN,iD,iT)/1e3;
        rows(k).VdP_W        = R.VdP(iN,iD,iT);
        rows(k).Reff_K_W     = R.Reff(iN,iD,iT);
        rows(k).Tj_C         = R.Tj(iN,iD,iT);
        rows(k).qmax_W       = R.qmax(iN,iD,iT);
        rows(k).phiTIM       = R.phiTIM(iN,iD,iT);
        rows(k).flag_lowGz   = R.flagLowGz(iN,iD);
        rows(k).flag_highU   = R.flagHighU(iN,iD);
        rows(k).flag_coarse  = R.flagCoarse(iN,iD);
    end
end
T = struct2table(rows);
end

function printSummary(T, tim, R, p0)
pad = T(T.TIM == "Insulating pad", :);
fprintf('\n=== Best geometry per pressure-drop budget (insulating pad; q = %g W) ===\n', p0.q);
fprintf('  The geometry is the same for every TIM, because R_TIM is a series offset.\n');
fprintf('  %-20s %5s %7s %6s %6s %6s %-12s %7s %7s %8s %7s  %s\n', 'design', 'N_ch', 'D_h mm', ...
    'w mm', 't_w mm', 'Re', 'regime', 'dP kPa', 'T_j C', 'q_max W', 'phi_TIM', 'flags');
for i = 1:height(pad)
    fprintf('  %-20s %5d %7.2f %6.2f %6.2f %6.0f %-12s %7.2f %7.1f %8.1f %7.3f  %s\n', pad.design(i), ...
        pad.N_ch(i), pad.Dh_mm(i), pad.w_mm(i), pad.tw_mm(i), pad.Re(i), pad.regime(i), ...
        pad.dP_kPa(i), pad.Tj_C(i), pad.qmax_W(i), pad.phiTIM(i), flagText(pad(i,:)));
end

fprintf('\n=== TIM comparison (T_j at %g W; q_max at T_j,max = %g C) ===\n', p0.q, p0.Tjmax);
fprintf('  %-16s %8s | %-26s | %-26s\n', '', 'R_TIM', 'baseline geometry', 'best geometry, dP <= 10 kPa');
fprintf('  %-16s %8s | %8s %8s %8s | %8s %8s %8s\n', 'TIM', 'K/W', 'T_j C', 'q_max W', 'phi', ...
    'T_j C', 'q_max W', 'phi');
for iT = 1:height(tim)
    rb = T(T.TIM == tim.name(iT) & T.design == "baseline (.tex)", :);
    r10 = T(T.TIM == tim.name(iT) & T.design == "best, dP <= 10 kPa", :);
    note = "";
    if ~tim.insul(iT), note = "  (not HV-insulating)"; end
    fprintf('  %-16s %8.3f | %8.1f %8.1f %8.3f | %8.1f %8.1f %8.3f%s\n', tim.name(iT), ...
        tim.BLT(iT)/(tim.k(iT)*p0.Ld*p0.Wd) + tim.Rc(iT)/(p0.Ld*p0.Wd), ...
        rb.Tj_C, rb.qmax_W, rb.phiTIM, r10.Tj_C, r10.qmax_W, r10.phiTIM, note);
end

f = R.feasible;
fprintf('\n  Feasible geometries: %d of %d (laminar %d, transitional %d, turbulent %d).\n', nnz(f), numel(f), ...
    nnz(R.regimeCode(:,:,1) == 1), nnz(R.regimeCode(:,:,1) == 2), nnz(R.regimeCode(:,:,1) == 3));
fprintf('  Flags among feasible: laminar Gz < 100: %d; u > %g m/s: %d; pitch > %g mm: %d.\n', ...
    nnz(R.flagLowGz), p0.uMax, nnz(R.flagHighU), p0.pitchMax*1e3, nnz(R.flagCoarse));
end

function s = flagText(row)
parts = strings(0);
if row.flag_lowGz,  parts(end+1) = "Gz<100"; end
if row.flag_highU,  parts(end+1) = "high u"; end
if row.flag_coarse, parts(end+1) = "coarse pitch"; end
if isempty(parts), s = "-"; else, s = strjoin(parts, ", "); end
end

function s = regimeName(code)
names = ["laminar", "transitional", "turbulent"];
s = reshape(names(code), size(code));
end

function T = sweepTable(S, R, tim)
% Long-format table of every feasible point (the table view of the figures).
nT = height(tim);
[NN, DD, TT] = ndgrid(S.Nch, S.Dh*1e3, 1:nT);
keep = repmat(R.feasible, 1, 1, nT);
g3 = @(A) A(keep);
f3 = @(A) g3(repmat(A, 1, 1, nT));
T = table(tim.name(TT(keep)), NN(keep), DD(keep), g3(R.w)*1e3, g3(R.tw)*1e3, g3(R.Re), ...
    regimeName(g3(R.regimeCode)), g3(R.Gz), g3(R.u), g3(R.hN), g3(R.heff), g3(R.etaF), ...
    g3(R.Rtim), g3(R.R1D), g3(R.Rsp), g3(R.Rconv), g3(R.Rcal), g3(R.Reff), g3(R.Tj), ...
    g3(R.qmax), g3(R.phiTIM), g3(R.dP)/1e3, g3(R.VdP), g3(R.Ppump), ...
    f3(R.flagLowGz), f3(R.flagHighU), f3(R.flagCoarse), ...
    'VariableNames', {'TIM','N_ch','Dh_mm','w_mm','tw_mm','Re','regime','Gz','u_m_s', ...
    'h_last_W_m2K','h_eff_W_m2K','eta_f','R_TIM','R_1D','R_sp','R_conv','R_cal','R_eff', ...
    'Tj_C','qmax_W','phi_TIM','dP_kPa','VdP_W','Ppump_W','flag_lowGz','flag_highU','flag_coarse'});
end

function s = mergeStructs(s, varargin)
for k = 1:numel(varargin)
    f = fieldnames(varargin{k});
    for j = 1:numel(f), s.(f{j}) = varargin{k}.(f{j}); end
end
end


%% ============================================================================
%  Figures
%  ============================================================================

function C = vizStyle()
% Colors: neutral chrome, a single-hue blue sequential ramp for magnitudes,
% and categorical slots in fixed order for the resistance layers.
C.surface  = hexColor("#fcfcfb");
C.ink1     = hexColor("#0b0b0b");
C.ink2     = hexColor("#52514e");
C.muted    = hexColor("#898781");
C.grid     = hexColor("#e1e0d9");
C.excluded = hexColor("#e1e0d9");     % neutral grey: designs not shown
cat = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300"];
C.cat = cell2mat(arrayfun(@hexColor, cat(:), 'UniformOutput', false));
seq = ["#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec", "#5598e7", "#3987e5", ...
       "#2a78d6", "#256abf", "#1c5cab", "#184f95", "#104281", "#0d366b"];
R13 = cell2mat(arrayfun(@hexColor, seq(:), 'UniformOutput', false));
C.seq      = interp1(linspace(0, 1, 13), R13, linspace(0, 1, 256));
C.seqMarks = interp1(linspace(0, 1, 10), R13(4:13, :), linspace(0, 1, 256));   % from step 250: small marks
end

function rgb = hexColor(s)
c = char(s);
rgb = sscanf(c(2:end), '%2x%2x%2x', [1 3])/255;
end

function styleAxes(ax, C)
set(ax, 'Color', C.surface, 'XColor', C.muted, 'YColor', C.muted, 'GridColor', C.grid, ...
    'GridAlpha', 1, 'GridLineStyle', '-', 'LineWidth', 0.75, 'FontSize', 10, ...
    'TickDir', 'out', 'TickLength', [0.006 0.006], 'Box', 'off', 'Layer', 'top');
end

function styleColorbar(cb, C, label)
cb.Color = C.muted;
cb.TickDirection = 'out';
cb.Box = 'off';
cb.Label.String = label;
cb.Label.Color = C.ink2;
cb.Label.FontSize = 10;
end

function haloContour(ax, X, Y, Z, levels, col, fmt, C, ls, labelLevels)
% Contour line with a surface-colored halo underneath, so it stays legible on the fill.
% labelLevels (optional): the subset of levels that get a text label.
if nargin < 9, ls = '-'; end
if nargin < 10, labelLevels = levels; end
if isscalar(levels), levels = [levels levels]; end
contour(ax, X, Y, Z, levels, 'LineColor', C.surface, 'LineWidth', 3);
[~, hc] = contour(ax, X, Y, Z, levels, 'LineColor', col, 'LineWidth', 1.1, 'LineStyle', ls, ...
    'ShowText', 'on', 'LabelFormat', fmt, 'LabelSpacing', 500);
hc.TextList = unique(labelLevels);
try, hc.LabelColor = col; catch, end      %#ok<CTCH> (LabelColor: R2022b+)
end

function decorateMap(ax, S, R, p0, C)
% Shared map dressing: axes, the two edges of the grey (excluded) region, baseline marker.
[X, Y] = meshgrid(S.Dh*1e3, S.Nch);
Dh = logspace(log10(S.Dh(1)), log10(S.Dh(end)), 400);
Nmax = p0.Wcp./(widthFromDh(Dh, p0.H) + p0.twMin);           % exact wall-thickness limit
plot(ax, Dh*1e3, Nmax, '-', 'Color', C.ink2, 'LineWidth', 1.25);
dP = R.dP(:,:,1);  dP(~R.feasible) = NaN;                     % dP does not depend on the TIM
contour(ax, X, Y, dP, S.dPmaxPlot*[1 1], 'LineColor', C.ink2, 'LineWidth', 1.25, 'LineStyle', '--');
set(ax, 'XScale', 'log', 'XTick', [0.75 1 1.5 2 3 4 5], 'XLim', [0.75 5], ...
    'YLim', [S.Nch(1) S.Nch(end)], 'YTick', 10:10:60);
plot(ax, S.DhBase*1e3, p0.Nch, 'o', 'MarkerSize', 8, 'MarkerFaceColor', C.ink1, ...
    'MarkerEdgeColor', C.surface, 'LineWidth', 1.5);
text(ax, S.DhBase*1e3*1.06, p0.Nch, 'baseline', 'Color', C.ink1, 'FontSize', 9, ...
    'VerticalAlignment', 'middle');
end

function fig = plotGeometryMap(S, R, iT, tim, p0, C)
% Figure 1: T_j over (D_h, N_ch) for one TIM, with dP and regime lines.
[X, Y] = meshgrid(S.Dh*1e3, S.Nch);
show = R.feasible & R.dP(:,:,iT) <= S.dPmaxPlot;
Z = R.Tj(:,:,iT);  Z(~show) = NaN;
fig = figure('Color', C.surface, 'Position', [60 60 940 640]);
ax = axes(fig);  styleAxes(ax, C);  hold(ax, 'on');
ax.Color = C.excluded;                                  % NaN (excluded) regions show grey
lims = [floor(min(Z(:))), ceil(max(Z(:)))];
contourf(ax, X, Y, Z, lims(1):1:lims(2), 'LineStyle', 'none');
colormap(ax, C.seq);  clim(ax, lims);          % fixed, so the overlay contours cannot rescale it
styleColorbar(colorbar(ax), C, sprintf('T_j at %g W per device  [\\circC]', p0.q));

dP = R.dP(:,:,iT)/1e3;  dP(~R.feasible) = NaN;
Re = R.Re(:,:,iT);      Re(~show) = NaN;
haloContour(ax, X, Y, dP, S.dPbudgets/1e3, C.ink2, '%g kPa', C, ':');   % the summary-table budgets
haloContour(ax, X, Y, Re, [2300 4000], C.ink1, 'Re %g', C, '-.');
text(ax, 3.3, 54, {'infeasible:', 'wall < 0.5 mm'}, 'Color', C.ink2, 'FontSize', 9, 'HorizontalAlignment', 'center');
text(ax, 0.9, 7, {'\DeltaP > 50 kPa'}, 'Color', C.ink2, 'FontSize', 9, 'HorizontalAlignment', 'center');
decorateMap(ax, S, R, p0, C);
xlabel(ax, 'Hydraulic diameter D_h  [mm]   (channel depth fixed at 5 mm; D_h sets the width)', 'Color', C.ink2);
ylabel(ax, 'Number of channels N_{ch}', 'Color', C.ink2);
title(ax, sprintf('Junction temperature vs. channel geometry (%s TIM)', lower(tim.name(iT))), 'Color', C.ink1);
subtitle(ax, sprintf('Last of %d devices; %g L/min at %g \\circC.  Dotted: \\DeltaP.  Dash-dot: flow regime.', ...
    p0.Ndev, p0.Vdot*60000, p0.Tin), 'Color', C.ink2);
end

function fig = plotQmaxMaps(S, R, tim, p0, C)
% Figure 2: q_max over (D_h, N_ch), one panel per TIM, shared color scale.
nT = height(tim);
[X, Y] = meshgrid(S.Dh*1e3, S.Nch);
show = R.feasible & R.dP(:,:,1) <= S.dPmaxPlot;          % dP does not depend on the TIM
vals = R.qmax(repmat(show, 1, 1, nT));
lims = [5*floor(min(vals)/5), 5*ceil(max(vals)/5)];
fig = figure('Color', C.surface, 'Position', [60 60 1100 820]);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for iT = 1:nT
    ax = nexttile(tl);  styleAxes(ax, C);  hold(ax, 'on');
    ax.Color = C.excluded;
    Z = R.qmax(:,:,iT);  Z(~show) = NaN;
    contourf(ax, X, Y, Z, lims(1):1:lims(2), 'LineStyle', 'none');
    colormap(ax, C.seq);  clim(ax, lims);
    z = Z(show);
    iso = setdiff(5*ceil(min(z)/5):5:5*floor(max(z)/5), p0.q);   % geometry variation within the panel
    if ~isempty(iso)
        haloContour(ax, X, Y, Z, iso, C.ink2, '%g W', C, ':', iso(mod(iso, 10) == 0));
    end
    if any(z >= p0.q) && any(z < p0.q)
        haloContour(ax, X, Y, Z, p0.q, C.ink1, '%g W', C, '-');
    end
    pct = 100*mean(z >= p0.q);
    if pct > 99 && pct < 100, pctStr = '>99';  elseif pct > 0 && pct < 1, pctStr = '<1';
    else, pctStr = sprintf('%.0f', pct); end
    text(ax, 0.97, 0.93, sprintf('%s %% of designs shown\ncarry %g W', pctStr, p0.q), ...
        'Units', 'normalized', 'Color', C.ink1, 'FontSize', 9, 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'top');                       % sits in the grey infeasible corner
    decorateMap(ax, S, R, p0, C);
    note = "";
    if ~tim.insul(iT), note = " (not HV-insulating)"; end
    rt = tim.BLT(iT)/(tim.k(iT)*p0.Ld*p0.Wd) + tim.Rc(iT)/(p0.Ld*p0.Wd);
    title(ax, sprintf('%s%s:  %g W/m-K, %g \\mum, R_{TIM} = %.2f K/W', tim.name(iT), note, ...
        tim.k(iT), tim.BLT(iT)*1e6, rt), 'Color', C.ink1, 'FontSize', 10, 'FontWeight', 'normal');
end
cb = colorbar(ax);  cb.Layout.Tile = 'east';
styleColorbar(cb, C, sprintf('q_{max}: heat per device at T_{j,max} = %g \\circC  [W]', p0.Tjmax));
sub = sprintf(['Shared color scale. Dotted: every 5 W. Solid black: %g W. Grey: wall < 0.5 mm (solid edge) ', ...
    'or \\DeltaP > 50 kPa (dashed edge).'], p0.q);
try
    title(tl, 'Allowable heat per device by TIM', 'Color', C.ink1, 'FontWeight', 'bold');
    subtitle(tl, sub, 'Color', C.ink2);
catch
    title(tl, {'Allowable heat per device by TIM', sub}, 'Color', C.ink1);
end
xlabel(tl, 'Hydraulic diameter D_h  [mm]   (channel depth fixed at 5 mm)', 'Color', C.ink2);
ylabel(tl, 'Number of channels N_{ch}', 'Color', C.ink2);
end

function picks = breakdownPicks(S, R, iNb, iDb)
% Baseline, a few-wide design, and the best design at dP <= 10 kPa.
[~, iNf] = min(abs(S.Nch - 6));  iDf = numel(S.Dh);         % 6 channels, D_h = 5 mm (square)
Tj = R.Tj(:,:,1);  Tj(~R.feasible | R.dP(:,:,1) > 10e3) = NaN;
[~, idx] = min(Tj(:));  [iNm, iDm] = ind2sub(size(Tj), idx);
iN = [iNb, iNf, iNm];  iD = [iDb, iDf, iDm];
head = ["Baseline (.tex)", "Few, wide", "Many, narrow (best at \DeltaP \leq 10 kPa)"];
for k = 1:3
    picks(k).iN = iN(k);  picks(k).iD = iD(k);  %#ok<AGROW>
    picks(k).label = sprintf('%s\n%d \\times D_h %.2f mm, %s, \\DeltaP %.1f kPa', head(k), S.Nch(iN(k)), ...
        S.Dh(iD(k))*1e3, regimeName(R.regimeCode(iN(k), iD(k), 1)), R.dP(iN(k), iD(k), 1)/1e3);
end
end

function fig = plotBreakdown(R, tim, p0, C, picks)
% Figure 3: stacked resistance breakdown, 3 geometries x 4 TIMs.
nT = height(tim);  nG = numel(picks);
layers = ["Rtim", "R1D", "Rsp", "Rconv", "Rcal"];
names  = ["R_{jc} package", "R_{TIM}", "R_{1D} base", "R_{sp} spreading", "R_{conv} channels", "R_{cal} coolant rise"];
Y = zeros(nG*nT, 6);  x = zeros(nG*nT, 1);  tick = strings(nG*nT, 1);
for g = 1:nG
    for iT = 1:nT
        k = (g - 1)*nT + iT;
        Y(k, 1) = p0.Rjc;
        for j = 1:numel(layers)
            Y(k, j + 1) = R.(layers(j))(picks(g).iN, picks(g).iD, iT);
        end
        x(k) = k + (g - 1);                 % one empty slot between groups
        tick(k) = tim.short(iT);
    end
end
tot = sum(Y, 2);
fig = figure('Color', C.surface, 'Position', [60 60 1250 620]);
ax = axes(fig);  styleAxes(ax, C);  hold(ax, 'on');
ax.YGrid = 'on';
b = bar(ax, x, Y, 0.4, 'stacked', 'EdgeColor', C.surface, 'LineWidth', 1);
for j = 1:6, b(j).FaceColor = C.cat(j, :); end
text(ax, x, tot + 0.02, compose('%.2f', tot), 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', 'Color', C.ink2, 'FontSize', 8);
yTop = 1.25*max(tot);
for g = 1:nG
    xs = x((g - 1)*nT + (1:nT));
    text(ax, mean(xs), yTop, picks(g).label, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'top', 'Color', C.ink1, 'FontSize', 9);
end
Rlim = (p0.Tjmax - p0.Tin)/p0.q;
yline(ax, Rlim, '--', sprintf('T_{j,max} at %g W', p0.q), 'Color', C.ink1, 'LineWidth', 1, ...
    'LabelHorizontalAlignment', 'left', 'LabelVerticalAlignment', 'top', 'FontSize', 8);
set(ax, 'XTick', x, 'XTickLabel', tick, 'XLim', [x(1) - 0.8, x(end) + 0.8], 'YLim', [0 yTop], ...
    'XTickLabelRotation', 0);
ylabel(ax, 'Thermal resistance, junction to coolant inlet  [K/W]', 'Color', C.ink2);
lg = legend(flip(b), flip(names), 'Location', 'eastoutside', 'Box', 'off');   % same order as the stack
lg.TextColor = C.ink2;  lg.FontSize = 9;
title(ax, 'Where the resistance sits: three channel geometries x four TIMs', 'Color', C.ink1);
subtitle(ax, sprintf('Bar totals are R_{eff} [K/W]; T_j = %g \\circC + q R_{eff}.', p0.Tin), 'Color', C.ink2);
end

function fig = plotTradeoff(S, R, iT, tim, p0, C)
% Figure 4: T_j vs. ideal pumping power for every feasible geometry (one TIM).
show = R.feasible & R.dP(:,:,iT) <= S.dPmaxPlot;
[NN, ~] = ndgrid(S.Nch, S.Dh);
xv = R.VdP(:,:,iT);  yv = R.Tj(:,:,iT);
x = xv(show);  y = yv(show);  n = NN(show);
fig = figure('Color', C.surface, 'Position', [60 60 940 620]);
ax = axes(fig);  styleAxes(ax, C);  hold(ax, 'on');
ax.YGrid = 'on';  ax.XGrid = 'on';  ax.XMinorGrid = 'off';  ax.XMinorTick = 'off';
scatter(ax, x, y, 24, n, 'filled', 'MarkerEdgeColor', C.surface, 'LineWidth', 0.5);
colormap(ax, C.seqMarks);
styleColorbar(colorbar(ax), C, 'Number of channels N_{ch}');
[xs, o] = sort(x);  ys = y(o);
front = ys <= cummin(ys);
plot(ax, xs(front), ys(front), '-', 'Color', C.ink1, 'LineWidth', 2);
iNb = find(S.Nch == p0.Nch);  [~, iDb] = min(abs(S.Dh - S.DhBase));
plot(ax, R.VdP(iNb, iDb, iT), R.Tj(iNb, iDb, iT), 'o', 'MarkerSize', 9, 'MarkerFaceColor', C.ink1, ...
    'MarkerEdgeColor', C.surface, 'LineWidth', 1.5);
text(ax, R.VdP(iNb, iDb, iT)*1.12, R.Tj(iNb, iDb, iT) + 0.6, 'baseline', 'Color', C.ink1, 'FontSize', 9);
xf = xs(front);  yf = ys(front);
[~, iF] = min(abs(log(xf) - (0.6*log(min(xf)) + 0.4*log(max(xf)))));   % a point 40 % along the front
text(ax, xf(iF), yf(iF) - 3, {'best T_j for a given', 'pumping power (front)'}, 'Color', C.ink1, ...
    'FontSize', 9, 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');   % below-left of the front: empty
set(ax, 'XScale', 'log', 'XTick', [0.1 0.2 0.5 1 2 5 10], 'XLim', [0.9*min(x), 1.1*max(x)]);
ax.XAxis.TickLabelFormat = '%g';
xlabel(ax, 'Ideal pumping power, total flow \times \DeltaP  [W]   (divide by pump efficiency for shaft power)', 'Color', C.ink2);
ylabel(ax, sprintf('T_j at %g W per device  [\\circC]', p0.q), 'Color', C.ink2);
title(ax, sprintf('Thermal-hydraulic trade-off (%s TIM)', lower(tim.name(iT))), 'Color', C.ink1);
dT = p0.q*(tim.BLT./(tim.k*p0.Ld*p0.Wd) - tim.BLT(iT)/(tim.k(iT)*p0.Ld*p0.Wd));
others = find((1:height(tim))' ~= iT);
parts = strings(numel(others), 1);
for j = 1:numel(others)
    parts(j) = sprintf('%s %+.0f \\circC', tim.short(others(j)), dT(others(j)));
end
subtitle(ax, {sprintf('Each dot is a feasible geometry with \\DeltaP \\leq %g kPa.', S.dPmaxPlot/1e3), ...
    char("Other TIMs shift every dot vertically: " + strjoin(parts, ", ") + ".")}, 'Color', C.ink2);
end
