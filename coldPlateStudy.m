%% coldPlateStudy.m  (pipeline v2)
% Liquid cold plate for a 650 V SiC MOSFET (ME 397 project): bottom-side-cooled
% (BSC, IMBG65R007M2H, TO-263-7) vs. top-side-cooled (TSC, IMDQ65R007M2H, Q-DPAK).
% Both packages carry the same die.
%
% Specs implemented:
%  - cold_plate_pipeline_v2.tex: network, PCB layer, Darcy-Weisbach pressure
%    drop, Sec. 9 regression.
%  - tim_grid.tex: sourced HV-insulating TIM catalog. It replaces the v2
%    Sec. 3.3 TIM table.
% Heat load: Simulink inverter losses (Power loss.xlsx), split evenly over the
% 6 switches; see operatingPoints().
%
% Backbone (last device in the flow):
%   T_j = T_in + q*R_eff
%   R_eff = R_jc + R_PCB + R_TIM + R_1D + R_sp + R_conv + R_cal   (R_PCB = 0 for TSC)
%
% Limitation (by design): q does NOT depend on T_j. The v2 Sec. 2 consistency
% loop (R_DS(on) rises 1.64x from 25 to 175 C) is omitted, because the
% Simulink model is not available to re-evaluate. Real losses at a hot
% junction would be higher.
%
% Deliberate changes vs. the .tex specs (none changes a regression value):
%  C1  Plate width W_cp is fixed. Wall thickness t_w = W_cp/N_ch - w, so
%      adding channels does not also enlarge the plate.
%  C2  The last-device Nusselt number is continuous: laminar
%      Nu_N = max(S_N*1.95*Gz^(1/3), Nu_fd), and that laminar value is used
%      inside the transitional blend. (Applying S only on the laminar branch
%      makes h_N jump ~45 % at Re = 2300.)
%  C3  Transitional friction is blended like Nu:
%      f_D = (1-g)*f_lam(2300) + g*f_turb(4000). (The v2 rule "larger of the
%      two" steps dP up ~24 % at Re = 2300.)
%  C4  Guards:
%      - infeasible walls are skipped before the fin calculation;
%      - low Gz, high velocity and coarse pitch are flagged;
%      - designs with dP > 50 kPa are greyed out in the plots.
%
% Conventions:
%  - [A] marks an assumed placeholder.
%  - SI units inside the model; mm, kPa, K-cm^2/W and degC only for printing
%    and plotting.
%
% Run from this folder:   >> coldPlateStudy
%  or headless:           matlab -batch "coldPlateStudy"
% Outputs: figures/*.png, results/*.csv, results/coldPlateStudy.mat
% Previous version (pipeline v1): v1/coldPlateStudy.m

clear; close all; clc;

%% 0) Settings -----------------------------------------------------------------
S.doRegression = true;    % v2 Sec. 9 regression + unit tests (PCB, TIM)
S.doChecks     = true;    % limit, continuity and consistency checks
S.makeFigures  = true;
S.saveOutputs  = true;
S.regTol       = 0.005;   % relative tolerance (0.5 %)

% Channel geometry sweep (channel depth H fixed; D_h sets the width)
S.Nch    = 4:60;                                     % number of channels [-]
S.DhBase = 2*2e-3*5e-3/(2e-3 + 5e-3);                % baseline 2 x 5 mm channel: D_h = 20/7 mm
S.Dh     = unique([logspace(log10(0.75e-3), log10(5e-3), 60), S.DhBase]);   % [m]

S.dPbudgets = [2 5 10 20]*1e3;   % pressure-drop budgets for the summary tables [Pa]
S.dPmaxPlot = 50e3;              % [A] designs above this dP are greyed out in the plots [Pa]

S.here = fileparts(mfilename('fullpath'));
if isempty(S.here), S.here = pwd; end
S.figDir = fullfile(S.here, 'figures');
S.resDir = fullfile(S.here, 'results');

%% 1) Inputs ---------------------------------------------------------------------
p0   = baselineInputs();        % v2 Sec. 8: TSC on the 60 x 150 mm plate, regression TIM
ops  = operatingPoints();       % Simulink loads per device
tcat = timCatalog();            % tim_grid.tex Sec. 8: 9 HV-insulating products
rows = timGridRows(tcat);       % tim_grid.tex Sec. 6: 11 product/condition rows
cfgs = configurations();        % 5 architecture / board / mounting cases
iRef = find(rows.no == 10);     % reference TIM: TGP 3000, 0.508 mm, 30 % (tim_grid.tex Sec. 7)

fprintf('Cold plate study, pipeline v2: T_in = %g C, %g L/min 50/50 WEG, T_j,max = %g C\n', ...
    p0.Tin, p0.Vdot*60000, p0.Tjmax);
fprintf('Simulink loads (total / 6 switches):\n');
for j = 1:height(ops)
    fprintf('  %-22s %7.1f W total -> q = %6.2f W per device (R_eff limit %.3f K/W)\n', ops.name(j), ...
        ops.Ptotal(j), ops.qDev(j), (p0.Tjmax - p0.Tin)/ops.qDev(j));
end

%% 2) Regression and unit tests ----------------------------------------------------
r0 = coldPlateModel(p0);          % v2 Sec. 9 TSC baseline (q = 100 W, regression TIM)
regTable = table();  unitTable = table();
if S.doRegression
    regTable  = regressionV2(r0, S.regTol);
    unitTable = unitTests(p0, tcat, S.regTol);
end

%% 3) Model checks ------------------------------------------------------------------
if S.doChecks
    modelChecks(p0, r0);
end

%% 4) Geometry sweep (per architecture; the TIM and PCB add in series) ---------------
tic;
GT = runGeometrySweep(S, applyArch(p0, "TSC", "none"));
GB = runGeometrySweep(S, applyArch(p0, "BSC", "FR4"));
fprintf('\nGeometry sweep: %d geometries x 2 architectures; %d feasible; %.2f s\n', ...
    numel(GT.feasible), nnz(GT.feasible), toc);
iNb = find(S.Nch == p0.Nch);
[~, iDb] = min(abs(S.Dh - S.DhBase));
assert(abs(GT.Rrest(iNb, iDb) - r0.Rrest) <= 1e-9*r0.Rrest, 'coldPlateStudy:sweep', ...
    'Sweep baseline point does not match the regression point.');

%% 5) Architecture cases (baseline channels) -----------------------------------------
Cases = runCases(p0, cfgs, rows, ops, iRef);
Comp  = architectureComparison(Cases, cfgs, ops);
BestG = bestGeometryTable(S, GT, GB, p0, cfgs, rows, ops, iNb, iDb);
printCases(Cases, Comp, BestG, cfgs, ops, p0);

%% 6) TIM grid -----------------------------------------------------------------------
TimRes  = timGridResults(p0, cfgs, rows, ops);
TimSens = timSensitivity(p0, tcat, ops);
printTimSummary(TimRes, cfgs, rows, ops, p0);

%% 7) Figures --------------------------------------------------------------------
figs = gobjects(0);
if S.makeFigures
    C = vizStyle();
    figs(end+1) = plotArchitectureBreakdown(Cases, rows, ops, p0, C);
    figs(end+1) = plotTjVsQ(Cases, cfgs, ops, p0, C);
    figs(end+1) = plotTimCatalog(TimRes, rows, ops, p0, C);
    figs(end+1) = plotTimSensitivity(TimSens, rows, ops, p0, C);
    figs(end+1) = plotGeometryMap(S, GT, rows, ops, p0, C);
    figs(end+1) = plotTradeoff(S, GT, rows, ops, p0, C);
end

%% 8) Save outputs -----------------------------------------------------------------
if S.saveOutputs
    if ~exist(S.resDir, 'dir'), mkdir(S.resDir); end
    if ~isempty(regTable),  writetable(regTable,  fullfile(S.resDir, 'regression_v2.csv')); end
    if ~isempty(unitTable), writetable(unitTable, fullfile(S.resDir, 'unit_tests.csv')); end
    writetable(Cases,   fullfile(S.resDir, 'cases.csv'));
    writetable(Comp,    fullfile(S.resDir, 'architecture_comparison.csv'));
    writetable(BestG,   fullfile(S.resDir, 'best_geometry.csv'));
    writetable(TimRes,  fullfile(S.resDir, 'tim_grid_results.csv'));
    writetable(TimSens, fullfile(S.resDir, 'tim_sensitivity.csv'));
    writetable(rows,    fullfile(S.resDir, 'tim_grid_rows.csv'));
    writetable([geometryTable(S, GT); geometryTable(S, GB)], fullfile(S.resDir, 'sweep_full.csv'));
    save(fullfile(S.resDir, 'coldPlateStudy.mat'), 'S', 'p0', 'ops', 'tcat', 'rows', 'cfgs', 'r0', ...
        'GT', 'GB', 'Cases', 'Comp', 'BestG', 'TimRes', 'TimSens', 'regTable', 'unitTable');
    if ~isempty(figs)
        if ~exist(S.figDir, 'dir'), mkdir(S.figDir); end
        names = ["fig1_architecture_breakdown", "fig2_Tj_vs_q", "fig3_tim_catalog", ...
                 "fig4_tim_sensitivity", "fig5_geometry_map_TSC", "fig6_thermal_hydraulic_tradeoff"];
        for i = 1:numel(figs)
            exportgraphics(figs(i), fullfile(S.figDir, names(i) + ".png"), ...
                'Resolution', 200, 'BackgroundColor', C.surface);
        end
        fprintf('Saved %d figures to %s\n', numel(figs), S.figDir);
    end
    fprintf('Saved tables and .mat to %s\n', S.resDir);
end


%% ===========================================================================
%  Inputs
%  ===========================================================================

function p = baselineInputs()
% v2 Sec. 8 baseline: TSC (Q-DPAK) on the 60 x 150 mm Al plate. SI units; [A] = assumed.
p = struct();
% Heat load
p.q    = 100;      % [W] per device: the v2 Sec. 9 regression value (cases use operatingPoints)
p.Ndev = 6;        % devices in a row along the flow [A]; design case = last device
% TIM, as an area-specific resistance R'' [m^2-K/W]; R_TIM = R''/A_TIM.
% The v2 baseline TIM (5 W/m-K, 300 um, R''c = 0) is used ONLY for the v2
% regression: tim_grid.tex Sec. 7 shows it is not an admissible (insulating)
% product. The cases use timGridRows().
p.RppTIM = 300e-6/5;
% PCB (BSC only)
p.pcb = pcbInputs();
% Cold plate (Al 6061-T6)
p.kcp   = 167;        % [W/m-K] [A]
p.tb    = 3e-3;       % base thickness between the TIM and the channels [m] [A]
p.L     = 150e-3;     % channel length along the flow [m] [A]
p.Wcp   = 60e-3;      % plate width, FIXED (change C1) [m] [A] = 20*(2 + 1) mm baseline
p.H     = 5e-3;       % channel depth, FIXED [m] [A]
p.twMin = 0.5e-3;     % minimum wall between channels [m] [A]
p.Nch   = 20;         % [A]
p.w     = 2e-3;       % channel width [m] [A]  -> D_h = 2.857 mm
% Coolant: 50/50 water-ethylene glycol (NREL); properties quoted at 70 C
p.Tin   = 65;         % plate inlet temperature [C]
p.Vdot  = 10/60000;   % total flow [m^3/s] (10 L/min)
p.rho   = 1038;       % [kg/m^3]
p.kf    = 0.42;       % [W/m-K]
p.cp    = 3494;       % [J/kg-K]
p.mu    = 1.26e-3;    % [Pa-s]
% Hydraulics (v2 Sec. 5)
p.frictionModel = "DW";   % "DW" Darcy-Weisbach + K(inf) (v2 default) or "MY" Muzychka-Yovanovich
p.Kinf    = 1.25;     % laminar entrance loss K(inf) [A]
p.Kminor  = 1.5;      % manifolds, inlet contraction, outlet expansion [A]
p.ks      = 0;        % equivalent sand-grain roughness [m]; 0 = hydraulically smooth
p.etaPump = 0.5;      % pump efficiency [A]
% Model options and flag thresholds
p.levequeShape = false;   % optional (fRe/16)^(1/3) shape factor on the Leveque term
p.uMax     = 3;           % [A] flag channel velocities above this [m/s]
p.pitchMax = 5e-3;        % [A] flag pitch above ~half the device size (smeared fins) [m]
% Package (sets arch, board, R_jc, A_case, T_j,max)
p = applyArch(p, "TSC", "none");
end

function p = applyArch(p, arch, board)
% Set the package (v2 Sec. 3.1) and the board.
% arch: "TSC" | "BSC";  board: "none" | "FR4" | "FR4filled" | "IMS".
pk = packageData(arch);
p.arch  = arch;
p.board = board;
p.part  = pk.part;
p.Rjc   = pk.Rjc;
p.Acase = pk.Acase;
p.Tjmax = pk.Tjmax;
end

function pk = packageData(arch)
% v2 Sec. 3.1 (datasheets). Areas are E1 x D1 from the outline drawings [A].
switch arch
    case "TSC"   % top drain tab faces the TIM and cold plate; PCB not in the main path
        pk.part = "IMDQ65R007M2H (Q-DPAK)";  pk.Rjc = 0.16;  pk.Acase = 12.01e-3*10.33e-3;
    case "BSC"   % drain tab soldered to the PCB; heat crosses the board
        pk.part = "IMBG65R007M2H (TO-263-7)";  pk.Rjc = 0.19;  pk.Acase = 9.5e-3*6.0e-3;
end
pk.Tjmax = 175;   % [C], both datasheets
end

function b = pcbInputs()
% v2 Sec. 8 PCB inputs (BSC only) [A].
b.Nv   = 54;        % thermal vias under the drain pad
b.d    = 0.30e-3;   % via drill diameter [m]
b.tp   = 25e-6;     % plating thickness [m]
b.tPCB = 1.6e-3;    % board thickness [m]
b.Apad = 57e-6;     % drain pad area [m^2] (= A_case of the TO-263-7)
b.kCu  = 390;       % [W/m-K]
b.kFR4 = 0.30;      % through-plane [W/m-K]
b.ts   = 75e-6;     % solder thickness [m]
b.ks   = 58;        % solder conductivity [W/m-K]
% IMS board: the dielectric replaces the via block (v2 Sec. 3.2). v2 gives no
% values; these are typical IMS dielectric values [A].
b.td   = 100e-6;    % dielectric thickness [m] [A]
b.kd   = 2.2;       % dielectric conductivity [W/m-K] [A]
end

function ops = operatingPoints()
% Simulink inverter losses, Power loss.xlsx (H. Nguyen, 2026-11-18):
% 400 V bus, IMBG65R007M2H / IMDQ65R007M2H (same die), 26 in wheel,
% 180 N-m listed. The losses are the total for all 6 switches, assumed evenly
% split. Both points apply to both packages. q does not depend on T_j
% (stated limitation).
name   = ["1200 RPM (92.8 mph)"; "200 RPM (15.5 mph)"];
short  = ["1200 RPM"; "200 RPM"];
rpm    = [1200; 200];
mph    = rpm*26*0.002975;          % the spreadsheet's conversion
Ptotal = [544.1; 1265];            % [W], whole inverter
qDev   = Ptotal/6;                 % [W] per device
ops = table(name, short, rpm, mph, Ptotal, qDev);
end

function cf = configurations()
% Architecture / board / mounting cases (v2 Sec. 6 sweeps; tim_grid.tex Sec. 2).
name  = ["TSC, one rigid plate"; "TSC, per-device clamping"; "BSC, FR-4, unfilled vias"; ...
         "BSC, FR-4, filled vias"; "BSC, IMS board"];
short = ["TSC rigid"; "TSC clamped"; "BSC FR-4"; "BSC FR-4 filled"; "BSC IMS"];
arch  = ["TSC"; "TSC"; "BSC"; "BSC"; "BSC"];
board = ["none"; "none"; "FR4"; "FR4filled"; "IMS"];
compliantOnly = [true; false; false; false; false];   % TSC on one rigid plate needs a compliant gap pad
colorSlot = [1; 1; 2; 3; 4];                          % plot color follows architecture / board
lineStyle = ["--"; "-"; "-"; "-"; "-"];               % TSC rigid dashed, TSC clamped solid
cf = table(name, short, arch, board, compliantOnly, colorSlot, lineStyle);
end

function tc = timCatalog()
% HV-insulating TIM catalog, tim_grid.tex Sec. 8 (supersedes pipeline v2 Sec. 3.3). SI units.
% Rimp: measured impedance (ASTM D5470 unless noted) at p_tab = [10 25 50 100 200] psi.
Cimp   = 6.4516e-4;          % 1 degC*in^2/W -> m^2*K/W
Rc_gap = 1.0e-4;             % m^2*K/W, contact term derived from TGP 2400 [7]
mk = @(name,mode,carrier,k,t0,Rimp,Rc,Vbd,Tpc,compliant,src) struct('name',string(name), ...
    'mode',string(mode),'carrier',string(carrier),'k',k,'t0',t0,'Rimp',Rimp,'Rc',Rc, ...
    'Vbd',Vbd,'Tpc',Tpc,'compliant',compliant,'src',string(src));
tc = [ ...
 mk('Sil-Pad 800','imp','fiberglass',1.6,0.127e-3,Cimp*[0.92 0.60 0.45 0.36 0.29],NaN,1700,NaN,false,'[3]')
 mk('Sil-Pad K-10','imp','Kapton',1.3,0.150e-3,Cimp*0.2*ones(1,5),NaN,6000,NaN,false,'[4] flat-plate')
 mk('Hi-Flow 300P 1.0mil','imp','polyimide',NaN,0.127e-3,Cimp*[0.13 0.13 0.12 0.12 0.12],NaN,5000,55,false,'[5]')
 mk('Hi-Flow 300P 1.5mil','imp','polyimide',NaN,0.127e-3,Cimp*[0.17 0.16 0.16 0.16 0.15],NaN,5000,55,false,'[5]')
 mk('Hi-Flow 300P 2.0mil','imp','polyimide',NaN,0.127e-3,Cimp*[0.19 0.19 0.19 0.18 0.18],NaN,5000,55,false,'[5]')
 mk('Hi Flow THF 500','imp','PEN',NaN,0.127e-3,Cimp*[0.79 0.71 0.70 0.67 0.61],NaN,4000,65,false,'[6]')
 mk('Gap Pad TGP 2400','bulk','fiberglass',2.4,[0.254 0.381 0.508 1.016 1.524 2.032]*1e-3,NaN,Rc_gap,3000,NaN,true,'[7]')
 mk('Gap Pad TGP 3000','bulk','fiberglass',3.0,[0.254 0.381 0.508 1.016 1.524 2.032]*1e-3,NaN,Rc_gap,3000,NaN,true,'[8] Rc [A]')
 mk('Gap Pad TGP 3000M','bulk','none',3.0,[1.0 1.5 2.0 2.5 3.18]*1e-3,NaN,Rc_gap,6000,NaN,true,'[9] Rc [A]') ];
end

function Rpp = timRpp(tm, pPsi, t0, defl)
% Area-specific TIM resistance [m^2-K/W] (tim_grid.tex Secs. 1 and 8).
%   imp:  measured impedance interpolated over the tabulated clamping pressures
%   bulk: conduction at the compressed thickness t0*(1 - defl), plus contact
pTab = [10 25 50 100 200];
switch tm.mode
    case "imp"
        pp  = min(max(pPsi, pTab(1)), pTab(end));     % clamp to the data range
        Rpp = interp1(pTab, tm.Rimp, pp);
    case "bulk"
        Rpp = t0*(1 - defl)/tm.k + tm.Rc;
end
end

function T = timGridRows(tc)
% The 11 product/condition rows of tim_grid.tex Sec. 6.
Cimp = 6.4516e-4;
def = { ...  % no, product, label, short label, two-line tick label (TeX), mode, pressure [psi], t0 [m], deflection, measured R''
     1, "Sil-Pad 800",         "Sil-Pad 800, 50 psi",          "Sil-Pad 800, 50 psi",   "Sil-Pad 800\newline50 psi",   "imp",  50,  NaN,      NaN,  NaN
     2, "Sil-Pad 800",         "Sil-Pad 800, 100 psi",         "Sil-Pad 800, 100 psi",  "Sil-Pad 800\newline100 psi",  "imp",  100, NaN,      NaN,  NaN
     3, "Sil-Pad K-10",        "Sil-Pad K-10, flat plate",     "Sil-Pad K-10",          "Sil-Pad K-10",                "imp",  50,  NaN,      NaN,  NaN
     4, "Hi-Flow 300P 1.0mil", "Hi-Flow 300P 1.0 mil, 50 psi", "Hi-Flow 300P 1.0 mil",  "Hi-Flow 300P\newline1.0 mil", "imp",  50,  NaN,      NaN,  NaN
     5, "Hi-Flow 300P 2.0mil", "Hi-Flow 300P 2.0 mil, 50 psi", "Hi-Flow 300P 2.0 mil",  "Hi-Flow 300P\newline2.0 mil", "imp",  50,  NaN,      NaN,  NaN
     6, "Hi Flow THF 500",     "Hi Flow THF 500, 50 psi",      "THF 500",               "THF 500",                     "imp",  50,  NaN,      NaN,  NaN
     7, "Gap Pad TGP 2400",    "TGP 2400, 1.016 mm, 30 %",     "TGP 2400, 1.016 mm",    "TGP 2400\newline1.016 mm",    "meas", NaN, 1.016e-3, 0.30, Cimp*0.61
     8, "Gap Pad TGP 2400",    "TGP 2400, 0.508 mm, 30 %",     "TGP 2400, 0.508 mm",    "TGP 2400\newline0.508 mm",    "bulk", NaN, 0.508e-3, 0.30, NaN
     9, "Gap Pad TGP 3000",    "TGP 3000, 0.381 mm, 20 %",     "TGP 3000, 0.381 mm",    "TGP 3000\newline0.381 mm",    "bulk", NaN, 0.381e-3, 0.20, NaN
    10, "Gap Pad TGP 3000",    "TGP 3000, 0.508 mm, 30 %",     "TGP 3000, 0.508 mm",    "TGP 3000\newline0.508 mm",    "bulk", NaN, 0.508e-3, 0.30, NaN
    11, "Gap Pad TGP 3000M",   "TGP 3000M, 1.0 mm, 30 %",      "TGP 3000M, 1.0 mm",     "TGP 3000M\newline1.0 mm",     "bulk", NaN, 1.0e-3,   0.30, NaN};
n = size(def, 1);
no = zeros(n,1);  product = strings(n,1);  label = strings(n,1);  short = strings(n,1);  tick = strings(n,1);
mode = strings(n,1);  Rpp = zeros(n,1);  k = NaN(n,1);  BLT = NaN(n,1);  Rc = NaN(n,1);
compliant = false(n,1);  Vbd = NaN(n,1);  Tpc = NaN(n,1);  src = strings(n,1);
for i = 1:n
    [no(i), product(i), label(i), short(i), tick(i), mode(i), pPsi, t0, defl, Rmeas] = def{i,:};
    tm = tc([tc.name] == product(i));
    switch mode(i)
        case "imp",  Rpp(i) = timRpp(tm, pPsi, NaN, NaN);  BLT(i) = tm.t0;   % supplied thickness
        case "bulk", Rpp(i) = timRpp(tm, NaN, t0, defl);   BLT(i) = t0*(1 - defl);
        case "meas", Rpp(i) = Rmeas;                        BLT(i) = t0*(1 - defl);
    end
    k(i) = tm.k;  compliant(i) = tm.compliant;  Vbd(i) = tm.Vbd;  Tpc(i) = tm.Tpc;  src(i) = tm.src;
    if ~isnan(tm.k), Rc(i) = Rpp(i) - BLT(i)/tm.k; end   % effective contact term (tim_grid.tex Sec. 5)
end
Rpp_Kcm2W = Rpp*1e4;
T = table(no, label, short, tick, product, mode, Rpp, Rpp_Kcm2W, k, BLT, Rc, compliant, Vbd, Tpc, src);
end

function adm = admissibleRows(rows, compliantOnly)
% tim_grid.tex Sec. 6: TSC on one rigid plate -> compliant gap pads only; otherwise all rows.
if compliantOnly, adm = rows.compliant; else, adm = true(height(rows), 1); end
end

function kB = bestAdmissibleRow(rows, compliantOnly)
Rpp = rows.Rpp;
Rpp(~admissibleRows(rows, compliantOnly)) = Inf;
[~, kB] = min(Rpp);
end


%% ===========================================================================
%  Model (one design point)
%  ===========================================================================

function r = coldPlateModel(p)
% Junction-to-coolant network for ONE design point (the last device in the flow).
g = channelGeometry(p);
r = g;
if ~g.feasible, return; end              % C4: no fin calculation for t_w < t_w,min

c  = channelFlowNu(p, g);                % Re, regime, Nu, h (plate mean and last device)
fn = finEfficiency(p, g, c.hN);          % walls as fins at the last device's h
hd = pressureDrop(p, g, c);
pc = pcbResistance(p.board, p.pcb);
th = thermalStack(p, g, c, fn.heff, pc);
r  = mergeStructs(r, c, fn, hd, th);

r.Tj     = p.Tin + p.q*r.Reff;           % junction temperature [C]
r.qmax   = (p.Tjmax - p.Tin)/r.Reff;     % heat per device that puts T_j at T_j,max [W]
r.TinMax = p.Tjmax - p.q*r.Reff;         % hottest coolant inlet that keeps T_j <= T_j,max [C]
r.TmN    = p.Tin + p.q*r.Rcal;           % bulk coolant at the last device [C]
r.Tout   = r.TmN + 0.5*p.q/(c.mdot*p.cp);

% Plate-level check value: uniform heating, mean h, total plate heat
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

function A = timArea(p)
% A_TIM: the Q-DPAK tab for TSC; the drain pad for BSC (conservative, no board spreading).
if p.arch == "TSC", A = p.Acase; else, A = p.pcb.Apad; end
end

function g = channelGeometry(p)
% N_ch rectangular channels w x H across a plate of FIXED width W_cp (C1).
g.Nch   = p.Nch;
g.w     = p.w;
g.H     = p.H;
g.Ac    = p.w*p.H;                        % flow area of one channel [m^2]
g.P     = 2*(p.w + p.H);                  % wetted perimeter of one channel [m]
g.Dh    = 4*g.Ac/g.P;                     % hydraulic diameter [m]
g.epsCh = min(p.w, p.H)/max(p.w, p.H);    % channel aspect ratio (<= 1)
g.pitch = p.Wcp/p.Nch;
g.tw    = g.pitch - p.w;                  % wall (fin) thickness [m]
g.feasible = g.tw >= p.twMin - 1e-12;
g.Atim  = timArea(p);                     % TIM area [m^2]
g.Asrc  = g.Atim;                         % heat source area for the base spreading (v2 Sec. 3.4)
g.Ap    = p.Wcp*p.L/p.Ndev;               % plate area owned by one device [m^2]
end

function c = channelFlowNu(p, g)
% Flow, regime and mean Nusselt numbers (v2 Sec. 4), with change C2.
c.mdot = p.rho*p.Vdot;
c.u    = p.Vdot/(p.Nch*g.Ac);             % mean channel velocity [m/s]
c.Re   = 4*c.mdot/(p.mu*p.Nch*g.P);       % = rho*u*D_h/mu
c.Pr   = p.mu*p.cp/p.kf;
c.Gz   = g.Dh*c.Re*c.Pr/p.L;
c.NuFd = nuFd(g.epsCh);                   % Shah & London, H1
c.SN   = positionFactor(p.Ndev, p.Ndev);  % last device, local h ~ x^(-1/3)
if p.levequeShape, shape = (fReFanning(g.epsCh)/16)^(1/3); else, shape = 1; end
ReL = 2300;  ReT = 4000;
if c.Re < ReL
    c.regimeCode = 1;  c.gamma = 0;
    c.Lh = 0.05*c.Re*g.Dh;  c.Lt = c.Lh*c.Pr;
    [c.NuMean, c.NuDev] = nuLaminar(c.Re, c.Pr, g.Dh, p.L, c.NuFd, c.SN, shape);
elseif c.Re < ReT
    c.regimeCode = 2;  c.gamma = (c.Re - ReL)/(ReT - ReL);
    c.Lh = 10*g.Dh;  c.Lt = 10*g.Dh;
    [NmL, NdL] = nuLaminar(ReL, c.Pr, g.Dh, p.L, c.NuFd, c.SN, shape);
    NuT = nuGnielinski(ReT, c.Pr, g.Dh, p.L, p.ks);
    c.NuMean = (1 - c.gamma)*NmL + c.gamma*NuT;      % Gnielinski (2013) blend
    c.NuDev  = (1 - c.gamma)*NdL + c.gamma*NuT;      % C2
else
    c.regimeCode = 3;  c.gamma = 1;
    c.Lh = 10*g.Dh;  c.Lt = 10*g.Dh;
    c.NuMean = nuGnielinski(c.Re, c.Pr, g.Dh, p.L, p.ks);
    c.NuDev  = c.NuMean;                             % S = 1 outside the laminar branch
end
c.S    = c.NuDev/c.NuMean;                % effective position factor
c.hbar = c.NuMean*p.kf/g.Dh;              % plate-mean h on the wetted surface [W/m^2-K]
c.hN   = c.NuDev*p.kf/g.Dh;               % h at the last device [W/m^2-K]
end

function [NuMean, NuDev] = nuLaminar(Re, Pr, Dh, L, NuFd, SN, shape)
% Mean laminar Nu (D_h basis, uniform wall flux): Leveque, floored at fully developed.
NuLev  = 1.95*(Dh*Re*Pr/L)^(1/3)*shape;
NuMean = max(NuLev, NuFd);
NuDev  = max(SN*NuLev, NuFd);             % C2: local value floored at Nu_fd
end

function Nu = nuGnielinski(Re, Pr, Dh, L, ks)
% Mean turbulent Nu, Gnielinski (1976) with entrance factor. Smooth-wall f
% (Petukhov) unless k_s > 0, then the Haaland f (v2 Sec. 4).
if ks > 0, f = haalandDarcy(Re, ks, Dh); else, f = (0.790*log(Re) - 1.64)^-2; end
Nu = (f/8)*(Re - 1000)*Pr/(1 + 12.7*sqrt(f/8)*(Pr^(2/3) - 1))*(1 + (Dh/L)^(2/3));
end

function f = haalandDarcy(Re, ks, Dh)
% Haaland (1983), Darcy friction factor; ks = 0 gives the smooth-wall value.
f = (-1.8*log10((ks/(3.7*Dh))^1.11 + 6.9/Re))^-2;
end

function Nu = nuFd(e)
% Fully developed laminar Nu, rectangular duct, H1 (Shah & London 1978).
Nu = 8.235*(1 - 2.0421*e + 3.0853*e^2 - 2.4765*e^3 + 1.0578*e^4 - 0.1861*e^5);
end

function fRe = fReFanning(e)
% Fully developed laminar Fanning fRe on the D_h basis (Shah & London); Darcy = 4x.
fRe = 24*(1 - 1.3553*e + 1.9467*e^2 - 1.7012*e^3 + 0.9564*e^4 - 0.2537*e^5);
end

function S = positionFactor(i, Ndev)
% Mean h over device i of Ndev equal segments, relative to the plate mean, for h ~ x^(-1/3).
x1 = (i - 1)/Ndev;  x2 = i/Ndev;
S  = (x2^(2/3) - x1^(2/3))/(x2 - x1);
end

function fn = finEfficiency(p, g, h)
% Channel walls as straight fins, adiabatic tip at the lid (lid area neglected; conservative).
fn.mf   = sqrt(2*h/(p.kcp*g.tw));
fn.etaF = tanh(fn.mf*g.H)/(fn.mf*g.H);
fn.heff = h*(g.w + 2*fn.etaF*g.H)/(g.w + g.tw);
end

function hd = pressureDrop(p, g, c)
% v2 Sec. 5: dP = (f_D*L/D_h + K(inf) + K_minor)*rho*u^2/2, with change C3.
% "MY": Muzychka-Yovanovich apparent friction (developing laminar flow),
% which already contains the entrance effect, so K(inf) is not added.
fLam  = @(Re) 4*fReFanning(g.epsCh)/Re;                % fully developed laminar, Darcy
fTurb = @(Re) haalandDarcy(Re, p.ks, g.Dh);
if p.frictionModel == "MY"
    fLam = @(Re) 4*fAppLaminarMY(Re, g, p.L);
    Kent = 0;
else
    Kent = p.Kinf;
end
switch c.regimeCode
    case 1, hd.fD = fLam(c.Re);
    case 2, hd.fD = (1 - c.gamma)*fLam(2300) + c.gamma*fTurb(4000);   % C3
    case 3, hd.fD = fTurb(c.Re);
end
qdyn       = p.rho*c.u^2/2;
hd.dPfric  = hd.fD*(p.L/g.Dh)*qdyn;       % channel friction [Pa]
hd.dPent   = Kent*qdyn;                   % entrance [Pa]
hd.dPminor = p.Kminor*qdyn;               % manifolds etc. [Pa]
hd.dPch    = hd.dPfric + hd.dPent;        % channels only
hd.dP      = hd.dPch + hd.dPminor;
hd.VdP     = p.Vdot*hd.dP;                % ideal hydraulic power [W]
hd.Ppump   = hd.VdP/p.etaPump;
end

function f = fAppLaminarMY(ReDh, g, L)
% Apparent Fanning friction, developing laminar flow (Muzychka & Yovanovich 2004, sqrt(A) basis).
e    = g.epsCh;
sqA  = sqrt(g.Ac);
ReA  = ReDh*sqA/g.Dh;
fReA = 12/(sqrt(e)*(1 + e)*(1 - 192*e/pi^5*tanh(pi/(2*e))));
zp   = L/(sqA*ReA);
f    = sqrt(fReA^2 + (3.44/sqrt(zp))^2)/ReA;
end

function pc = pcbResistance(board, b)
% v2 Sec. 3.2 (BSC only): R_PCB = R_sold + (R_via^-1 + R_FR4^-1)^-1. On IMS,
% the dielectric replaces the via block.
pc.Rsold = b.ts/(b.ks*b.Apad);
pc.Rvia = NaN;  pc.RFR4 = NaN;  pc.Rdiel = NaN;
switch board
    case "none"
        pc.Rsold = 0;  pc.R = 0;
    case {"FR4", "FR4filled"}
        if board == "FR4filled"
            Avia = pi*b.d^2/4;                                   % filled: full via area
        else
            Avia = pi*((b.d/2)^2 - (b.d/2 - b.tp)^2);            % plated annulus
        end
        pc.Rvia = b.tPCB/(b.Nv*b.kCu*Avia);
        pc.RFR4 = b.tPCB/(b.kFR4*(b.Apad - b.Nv*pi*b.d^2/4));
        pc.R    = pc.Rsold + 1/(1/pc.Rvia + 1/pc.RFR4);
    case "IMS"
        pc.Rdiel = b.td/(b.kd*b.Apad);
        pc.R     = pc.Rsold + pc.Rdiel;
end
end

function th = thermalStack(p, g, c, heff, pc)
% Conduction stack + convection + caloric resistance (v2 Secs. 1, 3, 4).
th.Rjc   = p.Rjc;
th.Rpcb  = pc.R;
th.Rtim  = p.RppTIM/g.Atim;
sp       = spreadingLee(heff, p.kcp, sqrt(g.Asrc/pi), sqrt(g.Ap/pi), p.tb);
th.Rsp   = sp.Rsp;  th.Bi = sp.Bi;  th.Phi = sp.Phi;  th.epsSp = sp.ratio;
th.R1D   = p.tb/(p.kcp*g.Ap);
th.Rconv = 1/(heff*g.Ap);
th.Rcal  = (p.Ndev - 0.5)/(c.mdot*p.cp);
th.Rrest = th.R1D + th.Rsp + th.Rconv + th.Rcal;      % cold-plate part (depends on geometry)
th.Reff  = th.Rjc + th.Rpcb + th.Rtim + th.Rrest;
th.phiTIM = th.Rtim/th.Reff;
th.pcb   = pc;
end

function sp = spreadingLee(h, k, r1, r2, t)
% Lee et al. (1995) spreading resistance, centre (maximum) value.
% Same formula as calcRsp in GUI 11_10_26/calcThermResis.m (r1 = source, r2 = plate).
sp.ratio  = r1/r2;
sp.tau    = t/r2;
sp.lambda = pi + 1/(sqrt(pi)*sp.ratio);
sp.Bi     = h*r2/k;
x         = sp.lambda/sp.Bi;
sp.Phi    = (tanh(sp.lambda*sp.tau) + x)/(1 + x*tanh(sp.lambda*sp.tau));
sp.Rsp    = (1 - sp.ratio)*sp.Phi/(pi*k*r1);
end


%% ===========================================================================
%  Regression, unit tests and checks
%  ===========================================================================

function T = regressionV2(r, tol)
% v2 Sec. 9: TSC baseline (Q-DPAK, regression TIM, q = 100 W).
ref = { ...
    "Re",                    r.Re,        1962
    "Pr",                    r.Pr,        10.48
    "Gz",                    r.Gz,        392
    "L_h [m]",               r.Lh,        0.280
    "L_t [m]",               r.Lt,        2.94
    "Nu_fd",                 r.NuFd,      4.48
    "Nu_lam (plate mean)",   r.NuMean,    14.3
    "h_bar [W/m2K]",         r.hbar,      2097
    "S_6",                   r.SN,        0.687
    "h_6 [W/m2K]",           r.hN,        1440
    "eta_f (at h_6)",        r.etaF,      0.877
    "h_eff,6 [W/m2K]",       r.heff,      5170
    "A_case [cm2]",          r.Atim*1e4,  1.24
    "A_p [cm2]",             r.Ap*1e4,    15.0
    "eps_sp",                r.epsSp,     0.288
    "Bi",                    r.Bi,        0.677
    "Phi",                   r.Phi,       1.46
    "R_1D [K/W]",            r.R1D,       0.0120
    "R_sp [K/W]",            r.Rsp,       0.317
    "R_conv [K/W]",          r.Rconv,     0.129
    "R_TIM [K/W]",           r.Rtim,      0.484
    "R_cal [K/W]",           r.Rcal,      0.0091
    "R_eff [K/W]",           r.Reff,      1.110
    "T_j at 100 W [C]",      r.Tj,        176.0
    "q_max [W]",             r.qmax,      99.1
    "phi_TIM",               r.phiTIM,    0.436
    "f_D",                   r.fD,        0.0334
    "dP friction [Pa]",      r.dPfric,    632
    "dP entrance [Pa]",      r.dPent,     451
    "dP minor [Pa]",         r.dPminor,   541
    "dP total [Pa]",         r.dP,        1623
    "ideal Vdot*dP [W]",     r.VdP,       0.271};
T = compareTable(ref, tol, 'Regression vs. cold_plate_pipeline_v2.tex Sec. 9');
end

function T = unitTests(p0, tc, tol)
% v2 Sec. 9 R_PCB unit test and tim_grid.tex Sec. 8 regression checks.
pu = pcbResistance("FR4", p0.pcb);
pf = pcbResistance("FR4filled", p0.pcb);
Cimp = 6.4516e-4;
A = 12.01e-3*10.33e-3;                                   % A_TIM = 1.2406e-4 m^2 (Q-DPAK tab)
pick = @(n) tc([tc.name] == n);
R1 = timRpp(pick("Gap Pad TGP 3000"),    NaN, 0.508e-3, 0.30);
R2 = timRpp(pick("Sil-Pad 800"),         50,  NaN, NaN);
R3 = timRpp(pick("Hi-Flow 300P 1.0mil"), 50,  NaN, NaN);
R4 = arrayfun(@(d) timRpp(pick("Gap Pad TGP 2400"), NaN, 1.016e-3, d), [0.1 0.2 0.3]);
meas = Cimp*[0.75 0.68 0.61];
ref = { ...
    "R_via, unfilled [K/W]",                       pu.Rvia,     3.52
    "R_FR4 [K/W]",                                 pu.RFR4,     100.3
    "R_sold [K/W]",                                pu.Rsold,    0.0227
    "R_PCB, unfilled vias [K/W]",                  pu.R,        3.42
    "R_PCB, filled vias [K/W]",                    pf.R,        1.09
    "TGP 3000 0.508 mm 30%: R'' [K-cm2/W]",        R1*1e4,      2.185
    "TGP 3000 0.508 mm 30%: R_TIM [K/W]",          R1/A,        1.762
    "Sil-Pad 800 50 psi: R'' [K-cm2/W]",           R2*1e4,      2.903
    "Sil-Pad 800 50 psi: R_TIM [K/W]",             R2/A,        2.340
    "Hi-Flow 300P 1.0 mil 50 psi: R'' [K-cm2/W]",  R3*1e4,      0.774
    "Hi-Flow 300P 1.0 mil 50 psi: R_TIM [K/W]",    R3/A,        0.624};
T1 = compareTable(ref, tol, 'Unit tests: R_PCB (v2 Sec. 9) and TIM catalog (tim_grid.tex Sec. 8)');
ref2 = { ...
    "TGP 2400 1.016 mm 10%: bulk vs. measured",    R4(1)*1e4,   meas(1)*1e4
    "TGP 2400 1.016 mm 20%: bulk vs. measured",    R4(2)*1e4,   meas(2)*1e4
    "TGP 2400 1.016 mm 30%: bulk vs. measured",    R4(3)*1e4,   meas(3)*1e4};
T2 = compareTable(ref2, 0.01, 'TIM bulk model vs. TGP 2400 measured impedance [K-cm2/W]');
T = [T1; T2];
end

function T = compareTable(ref, tol, heading)
% Print model vs. reference values and error() if any is outside tol.
quantity  = string(ref(:,1));
model     = cell2mat(ref(:,2));
reference = cell2mat(ref(:,3));
errPct    = 100*(model - reference)./reference;
pass      = abs(errPct) <= 100*tol;
T = table(quantity, model, reference, errPct, pass);
fprintf('\n=== %s (tolerance %.1f %%) ===\n', heading, 100*tol);
fprintf('  %-44s %12s %12s %9s\n', 'quantity', 'model', 'reference', 'err [%]');
for i = 1:height(T)
    mark = "";
    if ~T.pass(i), mark = "   <-- FAIL"; end
    fprintf('  %-44s %12.5g %12.5g %+9.3f%s\n', T.quantity(i), T.model(i), T.reference(i), T.errPct(i), mark);
end
if all(pass)
    fprintf('  PASS: all %d within %.1f %% (largest |err| = %.2f %%).\n', height(T), 100*tol, max(abs(errPct)));
else
    error('coldPlateStudy:regression', '%d of %d values are outside %.1f %% (%s).', nnz(~pass), ...
        height(T), 100*tol, heading);
end
end

function modelChecks(p0, r0)
% Limit, continuity and consistency checks; error() if any fails.
fprintf('\n=== Model checks ===\n');
ok = true;
% (a) Lee limits (v2 Sec. 3.4)
r1 = sqrt(r0.Asrc/pi);  r2 = sqrt(r0.Ap/pi);
hi = spreadingLee(1e8*p0.kcp/r2,  p0.kcp, r1, r2, p0.tb);
lo = spreadingLee(1e-8*p0.kcp/r2, p0.kcp, r1, r2, p0.tb);
lt = hi.lambda*hi.tau;
ok = checkLine('Lee, Bi -> inf gives Phi = tanh(lambda*tau)', abs(hi.Phi/tanh(lt) - 1), 1e-6) && ok;
ok = checkLine('Lee, Bi -> 0 gives Phi = coth(lambda*tau)',   abs(lo.Phi*tanh(lt) - 1), 1e-6) && ok;
fprintf('  spreading floor at h_eff -> inf (Q-DPAK): R_1D + R_sp = %.3f K/W (baseline %.3f)\n', ...
    r0.R1D + hi.Rsp, r0.R1D + r0.Rsp);
% (b) Duct limits
ok = checkLine('Nu_fd, square duct = 3.61',      abs(nuFd(1)/3.61 - 1),  0.005) && ok;
ok = checkLine('Nu_fd, parallel plates = 8.235', abs(nuFd(0)/8.235 - 1), 1e-9)  && ok;
ok = checkLine('(fRe)_D, square duct = 56.91',   abs(4*fReFanning(1)/56.91 - 1), 0.005) && ok;
% (c) Continuity across the regime boundaries (changes C2, C3)
for chk = [20 2300; 8 4000]'
    N = chk(1);  ReB = chk(2);
    DhB = DhAtRe(p0, N, ReB);
    a = evalGeom(p0, N, DhB*(1 + 1e-4));
    b = evalGeom(p0, N, DhB*(1 - 1e-4));
    step = max(abs([b.heff/a.heff, b.dP/a.dP, b.Reff/a.Reff] - 1));
    ok = checkLine(sprintf('continuity at Re = %d (N = %d, D_h = %.2f mm): max step', ReB, N, DhB*1e3), ...
        step, 0.02) && ok;
end
% (d) Energy balance and plate-level consistency
ok = checkLine('energy balance: mdot*cp*(T_out - T_in) = N_dev*q', ...
    abs(r0.mdot*p0.cp*(r0.Tout - p0.Tin)/(p0.Ndev*p0.q) - 1), 1e-9) && ok;
Rapprox = 1/(r0.hEffBar*p0.Wcp*p0.L) + 1/(2*r0.mdot*p0.cp);
ok = checkLine('R_plate vs. its small-NTU approximation', abs(r0.Rplate/Rapprox - 1), 0.01) && ok;
% (e) Friction models (v2 Sec. 9 note): channels-only dP
pMY = p0;  pMY.frictionModel = "MY";  rMY = coldPlateModel(pMY);
ok = checkLine('Darcy-Weisbach channels-only dP = 1082 Pa (v2 Sec. 9)', abs(r0.dPch/1082 - 1), 0.005) && ok;
ok = checkLine('Muzychka-Yovanovich channels-only dP = 1028 Pa',        abs(rMY.dPch/1028 - 1), 0.005) && ok;
% (f) v1 spot check (independent hand calculation): v1 package area and M-Y friction,
%     N = 30, w = 1 mm, t_w = 1 mm
p1 = p0;  p1.Acase = 10.2e-3^2;  p1.frictionModel = "MY";
s = evalWidth(p1, 30, 1e-3);
ok = checkLine('v1 spot check N = 30, w = 1 mm: R_1D+R_sp+R_conv+R_cal = 0.425 K/W', abs(s.Rrest/0.425 - 1), 0.01) && ok;
ok = checkLine('v1 spot check N = 30, w = 1 mm: dP = 4.55 kPa', abs(s.dP/4550 - 1), 0.01) && ok;
if ok
    fprintf('  PASS: all model checks.\n');
else
    error('coldPlateStudy:checks', 'One or more model checks failed (see above).');
end
end

function ok = checkLine(name, err, tol)
ok = err <= tol;
if ok, verdict = "pass"; else, verdict = "FAIL"; end
fprintf('  %-72s %9.2e  (tol %.0e)  %s\n', name, err, tol, verdict);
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
% Channel width giving D_h at fixed depth H: D_h = 2wH/(w + H), valid for D_h < 2H.
w = Dh.*H./(2*H - Dh);
end


%% ===========================================================================
%  Cases, sweeps and tables
%  ===========================================================================

function G = runGeometrySweep(S, p)
% Geometry-only quantities over N_ch x D_h for one architecture. Arrays are
% [N_ch, D_h]; NaN = infeasible. R_TIM, R_jc and R_PCB are added later (series).
nN = numel(S.Nch);  nD = numel(S.Dh);
F = ["Rrest","R1D","Rsp","Rconv","Rcal","Re","regimeCode","Gz","u","S","hN","heff","etaF", ...
     "fD","dPfric","dPent","dPminor","dP","VdP","Ppump","w","tw","P","epsCh","Bi"];
B = ["feasible","flagLowGz","flagThDev","flagHighU","flagCoarse"];
for f = F, G.(f) = NaN(nN, nD); end
for f = B, G.(f) = false(nN, nD); end
for iN = 1:nN
    p.Nch = S.Nch(iN);
    for iD = 1:nD
        p.w = widthFromDh(S.Dh(iD), p.H);
        r = coldPlateModel(p);
        if ~r.feasible, continue; end
        for f = F, G.(f)(iN, iD) = r.(f); end
        for f = B, G.(f)(iN, iD) = r.(f); end
    end
end
G.arch = p.arch;
end

function [iN, iD] = bestGeometry(G, budget)
% Lowest cold-plate resistance among feasible geometries with dP <= budget.
Rr = G.Rrest;
Rr(~G.feasible | G.dP > budget) = NaN;
[m, idx] = min(Rr(:));
if isnan(m), iN = NaN;  iD = NaN;  return; end
[iN, iD] = ind2sub(size(Rr), idx);
end

function C = runCases(p0, cfgs, rows, ops, iRef)
% Every configuration x {reference TIM, best admissible TIM} x operating point, baseline channels.
recs = struct([]);
for i = 1:height(cfgs)
    p = applyArch(p0, cfgs.arch(i), cfgs.board(i));
    adm = admissibleRows(rows, cfgs.compliantOnly(i));
    choice = [iRef, bestAdmissibleRow(rows, cfgs.compliantOnly(i))];
    tag = ["reference (TGP 3000, 0.508 mm)", "best admissible"];
    for t = 1:2
        k = choice(t);
        p.RppTIM = rows.Rpp(k);
        r = coldPlateModel(p);
        for j = 1:height(ops)
            q = ops.qDev(j);
            n = numel(recs) + 1;
            recs(n).config      = cfgs.name(i);
            recs(n).configShort = cfgs.short(i);
            recs(n).timChoice   = tag(t);
            recs(n).timRow      = rows.no(k);
            recs(n).timLabel    = rows.label(k);
            recs(n).timShort    = rows.short(k);
            recs(n).timAdmissible = adm(k);
            recs(n).op          = ops.short(j);
            recs(n).q_W         = q;
            recs(n).Rjc         = r.Rjc;
            recs(n).Rpcb        = r.Rpcb;
            recs(n).Rtim        = r.Rtim;
            recs(n).R1D         = r.R1D;
            recs(n).Rsp         = r.Rsp;
            recs(n).Rconv       = r.Rconv;
            recs(n).Rcal        = r.Rcal;
            recs(n).Reff        = r.Reff;
            recs(n).Tj_C        = p.Tin + q*r.Reff;
            recs(n).margin_K    = p.Tjmax - (p.Tin + q*r.Reff);
            recs(n).qmax_W      = r.qmax;
            recs(n).TinMax_C    = p.Tjmax - q*r.Reff;
            recs(n).phiTIM      = r.phiTIM;
            recs(n).pass        = p.Tin + q*r.Reff <= p.Tjmax;
        end
    end
end
C = struct2table(recs);
end

function T = architectureComparison(Cases, cfgs, ops)
% v2 Sec. 6 output (4): T_j,BSC - T_j,TSC at equal q, and q_max,TSC/q_max,BSC (best admissible TIMs).
B = Cases(Cases.timChoice == "best admissible", :);
recs = struct([]);
tscs = cfgs.short(cfgs.arch == "TSC");
bscs = cfgs.short(cfgs.arch == "BSC");
for a = 1:numel(tscs)
    for b = 1:numel(bscs)
        for j = 1:height(ops)
            t = B(B.configShort == tscs(a) & B.op == ops.short(j), :);
            s = B(B.configShort == bscs(b) & B.op == ops.short(j), :);
            n = numel(recs) + 1;
            recs(n).TSC = tscs(a);  recs(n).BSC = bscs(b);  recs(n).op = ops.short(j);
            recs(n).q_W = ops.qDev(j);
            recs(n).Tj_TSC_C = t.Tj_C;  recs(n).Tj_BSC_C = s.Tj_C;
            recs(n).dTj_BSC_minus_TSC_K = s.Tj_C - t.Tj_C;
            recs(n).qmax_TSC_W = t.qmax_W;  recs(n).qmax_BSC_W = s.qmax_W;
            recs(n).qmax_ratio_TSC_over_BSC = t.qmax_W/s.qmax_W;
        end
    end
end
T = struct2table(recs);
end

function T = bestGeometryTable(S, GT, GB, p0, cfgs, rows, ops, iNb, iDb)
% Per configuration (best admissible TIM): baseline channels and the lowest-R
% feasible geometry under each pressure-drop budget, with T_j at both loads.
recs = struct([]);
for i = 1:height(cfgs)
    p  = applyArch(p0, cfgs.arch(i), cfgs.board(i));
    pc = pcbResistance(p.board, p.pcb);
    kB = bestAdmissibleRow(rows, cfgs.compliantOnly(i));
    Rtim = rows.Rpp(kB)/timArea(p);
    if p.arch == "TSC", G = GT; else, G = GB; end
    for b = [NaN, S.dPbudgets]
        if isnan(b)
            iN = iNb;  iD = iDb;  label = "baseline (.tex)";
        else
            [iN, iD] = bestGeometry(G, b);
            if isnan(iN), continue; end
            label = sprintf("best, dP <= %g kPa", b/1e3);
        end
        Reff = p.Rjc + pc.R + Rtim + G.Rrest(iN, iD);
        n = numel(recs) + 1;
        recs(n).config  = cfgs.short(i);
        recs(n).TIM     = rows.short(kB);
        recs(n).design  = label;
        recs(n).N_ch    = S.Nch(iN);
        recs(n).Dh_mm   = S.Dh(iD)*1e3;
        recs(n).w_mm    = G.w(iN, iD)*1e3;
        recs(n).tw_mm   = G.tw(iN, iD)*1e3;
        recs(n).Re      = G.Re(iN, iD);
        recs(n).regime  = regimeName(G.regimeCode(iN, iD));
        recs(n).dP_kPa  = G.dP(iN, iD)/1e3;
        recs(n).VdP_W   = G.VdP(iN, iD);
        recs(n).Rrest   = G.Rrest(iN, iD);
        recs(n).Reff    = Reff;
        recs(n).qmax_W  = (p.Tjmax - p.Tin)/Reff;
        for j = 1:height(ops)
            nm = matlab.lang.makeValidName("Tj_" + ops.short(j) + "_C");
            recs(n).(nm) = p.Tin + ops.qDev(j)*Reff;
        end
        recs(n).pass_1200 = p.Tin + ops.qDev(1)*Reff <= p.Tjmax;
        recs(n).pass_200  = p.Tin + ops.qDev(2)*Reff <= p.Tjmax;
        recs(n).flag_lowGz = G.flagLowGz(iN, iD);
    end
end
T = struct2table(recs);
end

function T = timGridResults(p0, cfgs, rows, ops)
% Every TIM grid row on every configuration, at the baseline channels.
recs = struct([]);
for i = 1:height(cfgs)
    p = applyArch(p0, cfgs.arch(i), cfgs.board(i));
    adm = admissibleRows(rows, cfgs.compliantOnly(i));
    for k = 1:height(rows)
        p.RppTIM = rows.Rpp(k);
        r = coldPlateModel(p);
        n = numel(recs) + 1;
        recs(n).config     = cfgs.short(i);
        recs(n).row        = rows.no(k);
        recs(n).TIM        = rows.label(k);
        recs(n).admissible = adm(k);
        recs(n).needsPerDeviceClamping = p.arch == "TSC" && ~rows.compliant(k);
        recs(n).mayNotReflow = ~isnan(rows.Tpc(k)) && rows.Tpc(k) >= p.Tin;   % tim_grid.tex Sec. 7
        recs(n).Rpp_Kcm2W  = rows.Rpp(k)*1e4;
        recs(n).Rtim       = r.Rtim;
        recs(n).Reff       = r.Reff;
        recs(n).phiTIM     = r.phiTIM;
        recs(n).qmax_W     = r.qmax;
        recs(n).Tj_1200_C  = p.Tin + ops.qDev(1)*r.Reff;
        recs(n).Tj_200_C   = p.Tin + ops.qDev(2)*r.Reff;
        recs(n).pass_1200  = adm(k) && p.Tin + ops.qDev(1)*r.Reff <= p.Tjmax;
        recs(n).pass_200   = adm(k) && p.Tin + ops.qDev(2)*r.Reff <= p.Tjmax;
    end
end
T = struct2table(recs);
end

function T = timSensitivity(p0, tc, ops)
% tim_grid.tex Sec. 6 sensitivity grids at the baseline channels and the 1200 RPM load.
% Columns for TSC (Q-DPAK tab) and BSC on FR-4 with filled vias (drain pad).
q  = ops.qDev(1);
pT = applyArch(p0, "TSC", "none");       rT = coldPlateModel(pT);
pB = applyArch(p0, "BSC", "FR4filled");  rB = coldPlateModel(pB);
baseT = pT.Rjc + rT.Rpcb + rT.Rrest;     AT = timArea(pT);
baseB = pB.Rjc + rB.Rpcb + rB.Rrest;     AB = timArea(pB);
mkRow = @(mode, product, k, t0, defl, Rc, pPsi, Rpp, compliant) struct('mode', mode, ...
    'product', product, 'k', k, 't0_mm', t0*1e3, 'deflection', defl, 'Rc_Kcm2W', Rc*1e4, ...
    'p_psi', pPsi, 'Rpp_Kcm2W', Rpp*1e4, 'compliant', compliant, ...
    'Rtim_TSC', Rpp/AT, 'Tj_TSC_C', pT.Tin + q*(baseT + Rpp/AT), 'qmax_TSC_W', (pT.Tjmax - pT.Tin)/(baseT + Rpp/AT), ...
    'Rtim_BSC', Rpp/AB, 'Tj_BSC_C', pB.Tin + q*(baseB + Rpp/AB), 'qmax_BSC_W', (pB.Tjmax - pB.Tin)/(baseB + Rpp/AB));
cells = {};
% Bulk mode (gap pads): k x t0 x deflection x R''c
for k = [2.4 3.0]
    for t0 = [0.254 0.381 0.508 1.016 1.5 2.0]*1e-3
        for d = [0.1 0.2 0.3]
            for Rc = [0.5 1.0 1.5]*1e-4
                cells{end+1} = mkRow("bulk", sprintf("gap pad, k = %.1f", k), k, t0, d, Rc, NaN, ...
                    t0*(1 - d)/k + Rc, true);                                      %#ok<AGROW>
            end
        end
    end
end
% Impedance mode (laminated products): clamping pressure
for m = find([tc.mode] == "imp")
    for pPsi = [10 25 50 100 200]
        cells{end+1} = mkRow("imp", tc(m).name, tc(m).k, tc(m).t0, NaN, NaN, pPsi, ...
            timRpp(tc(m), pPsi, NaN, NaN), false);                                  %#ok<AGROW>
    end
end
T = struct2table([cells{:}]');
end

function T = geometryTable(S, G)
% Long-format table of every feasible geometry for one architecture (geometry-only values).
[NN, DD] = ndgrid(S.Nch, S.Dh*1e3);
k = G.feasible;
T = table(repmat(string(G.arch), nnz(k), 1), NN(k), DD(k), G.w(k)*1e3, G.tw(k)*1e3, G.Re(k), ...
    regimeName(G.regimeCode(k)), G.Gz(k), G.u(k), G.hN(k), G.heff(k), G.etaF(k), G.R1D(k), G.Rsp(k), ...
    G.Rconv(k), G.Rcal(k), G.Rrest(k), G.fD(k), G.dP(k)/1e3, G.VdP(k), G.Ppump(k), ...
    G.flagLowGz(k), G.flagHighU(k), G.flagCoarse(k), ...
    'VariableNames', {'arch','N_ch','Dh_mm','w_mm','tw_mm','Re','regime','Gz','u_m_s','h_last_W_m2K', ...
    'h_eff_W_m2K','eta_f','R_1D','R_sp','R_conv','R_cal','R_coldplate','f_D','dP_kPa','VdP_W','Ppump_W', ...
    'flag_lowGz','flag_highU','flag_coarse'});
end

function printCases(Cases, Comp, BestG, cfgs, ops, p0)
fprintf('\n=== Architecture cases, baseline channels (20 x 2 x 5 mm) ===\n');
fprintf('  %-16s %-31s %7s %7s | %9s %9s | %8s %11s\n', 'configuration', 'TIM', 'R_TIM', 'R_eff', ...
    'T_j 1200', 'T_j 200', 'q_max W', 'T_in,max C');
for i = 1:height(cfgs)
    for t = ["reference (TGP 3000, 0.508 mm)", "best admissible"]
        a = Cases(Cases.configShort == cfgs.short(i) & Cases.timChoice == t & Cases.op == ops.short(1), :);
        b = Cases(Cases.configShort == cfgs.short(i) & Cases.timChoice == t & Cases.op == ops.short(2), :);
        fprintf('  %-16s %-31s %7.3f %7.3f | %8.1f%s %8.1f%s | %8.1f %11.1f\n', cfgs.short(i), ...
            a.timLabel, a.Rtim, a.Reff, a.Tj_C, passMark(a.pass), b.Tj_C, passMark(b.pass), a.qmax_W, a.TinMax_C);
    end
end
fprintf('  (+ = meets T_j,max = %g C;  T_in,max is for the 1200 RPM load)\n', p0.Tjmax);

fprintf('\n=== Architecture comparison, best admissible TIMs (v2 output 4) ===\n');
for j = 1:height(ops)
    c = Comp(Comp.op == ops.short(j) & Comp.TSC == "TSC clamped", :);
    for i = 1:height(c)
        fprintf('  %-9s q = %6.1f W: T_j(%s) - T_j(TSC clamped) = %+7.1f K;  q_max ratio TSC/BSC = %.2f\n', ...
            ops.short(j), c.q_W(i), c.BSC(i), c.dTj_BSC_minus_TSC_K(i), c.qmax_ratio_TSC_over_BSC(i));
    end
end

fprintf('\n=== Channel geometry per pressure-drop budget (best admissible TIM per configuration) ===\n');
fprintf('  %-16s %-21s %-20s %5s %7s %7s %-12s %8s %9s %9s\n', 'configuration', 'TIM', 'design', 'N_ch', ...
    'D_h mm', 'dP kPa', 'regime', 'q_max W', 'T_j 1200', 'T_j 200');
for i = 1:height(BestG)
    fprintf('  %-16s %-21s %-20s %5d %7.2f %7.2f %-12s %8.1f %8.1f%s %8.1f%s\n', BestG.config(i), ...
        BestG.TIM(i), BestG.design(i), BestG.N_ch(i), BestG.Dh_mm(i), BestG.dP_kPa(i), BestG.regime(i), ...
        BestG.qmax_W(i), BestG.Tj_1200RPM_C(i), passMark(BestG.pass_1200(i)), BestG.Tj_200RPM_C(i), ...
        passMark(BestG.pass_200(i)));
end
end

function printTimSummary(TimRes, cfgs, rows, ops, p0)
fprintf('\n=== TIM grid (tim_grid.tex Sec. 6), baseline channels ===\n');
for i = 1:height(cfgs)
    t = TimRes(TimRes.config == cfgs.short(i) & TimRes.admissible, :);
    [~, b] = max(t.qmax_W);
    fprintf('  %-16s %2d admissible rows; best %-30s q_max %6.1f W; rows meeting %s: %d, %s: %d\n', ...
        cfgs.short(i), height(t), t.TIM(b), t.qmax_W(b), ops.short(1), nnz(t.pass_1200), ...
        ops.short(2), nnz(t.pass_200));
end
nr = rows.label(~isnan(rows.Tpc) & rows.Tpc >= p0.Tin);
if ~isempty(nr)
    fprintf('  May not reflow (phase change at or above T_in = %g C): %s\n', p0.Tin, strjoin(nr, ', '));
end
end

function s = passMark(tf)
if tf, s = "+"; else, s = " "; end
end

function s = regimeName(code)
names = ["laminar", "transitional", "turbulent"];
s = reshape(names(code), size(code));
end

function s = mergeStructs(s, varargin)
for k = 1:numel(varargin)
    f = fieldnames(varargin{k});
    for j = 1:numel(f), s.(f{j}) = varargin{k}.(f{j}); end
end
end


%% ===========================================================================
%  Figures
%  ===========================================================================

function C = vizStyle()
% Neutral chrome, a single-hue blue sequential ramp for magnitudes, and
% categorical slots in fixed order.
C.surface  = hexColor("#fcfcfb");
C.ink1     = hexColor("#0b0b0b");
C.ink2     = hexColor("#52514e");
C.muted    = hexColor("#898781");
C.grid     = hexColor("#e1e0d9");
C.excluded = hexColor("#e1e0d9");
cat = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"];
C.cat = cell2mat(arrayfun(@hexColor, cat(:), 'UniformOutput', false));
seq = ["#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec", "#5598e7", "#3987e5", ...
       "#2a78d6", "#256abf", "#1c5cab", "#184f95", "#104281", "#0d366b"];
R13 = cell2mat(arrayfun(@hexColor, seq(:), 'UniformOutput', false));
C.seq      = interp1(linspace(0, 1, 13), R13, linspace(0, 1, 256));
C.seqMarks = interp1(linspace(0, 1, 10), R13(4:13, :), linspace(0, 1, 256));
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
cb.Color = C.muted;  cb.TickDirection = 'out';  cb.Box = 'off';
cb.Label.String = label;  cb.Label.Color = C.ink2;  cb.Label.FontSize = 10;
end

function haloContour(ax, X, Y, Z, levels, col, fmt, C, ls, labelLevels)
% Contour line with a surface-colored halo, so it stays legible on the fill.
if nargin < 9, ls = '-'; end
if nargin < 10, labelLevels = levels; end
if isscalar(levels), levels = [levels levels]; end
contour(ax, X, Y, Z, levels, 'LineColor', C.surface, 'LineWidth', 3);
[~, hc] = contour(ax, X, Y, Z, levels, 'LineColor', col, 'LineWidth', 1.1, 'LineStyle', ls, ...
    'ShowText', 'on', 'LabelFormat', fmt, 'LabelSpacing', 500);
hc.TextList = unique(labelLevels);
try, hc.LabelColor = col; catch, end      %#ok<CTCH> (LabelColor: R2022b+)
end

function decorateMap(ax, S, G, p0, C)
% Shared map dressing: axes, the two edges of the grey (excluded) region, baseline marker.
[X, Y] = meshgrid(S.Dh*1e3, S.Nch);
Dh = logspace(log10(S.Dh(1)), log10(S.Dh(end)), 400);
Nmax = p0.Wcp./(widthFromDh(Dh, p0.H) + p0.twMin);
plot(ax, Dh*1e3, Nmax, '-', 'Color', C.ink2, 'LineWidth', 1.25);
dP = G.dP;  dP(~G.feasible) = NaN;
contour(ax, X, Y, dP, S.dPmaxPlot*[1 1], 'LineColor', C.ink2, 'LineWidth', 1.25, 'LineStyle', '--');
set(ax, 'XScale', 'log', 'XTick', [0.75 1 1.5 2 3 4 5], 'XLim', [0.75 5], ...
    'YLim', [S.Nch(1) S.Nch(end)], 'YTick', 10:10:60);
plot(ax, S.DhBase*1e3, p0.Nch, 'o', 'MarkerSize', 8, 'MarkerFaceColor', C.ink1, ...
    'MarkerEdgeColor', C.surface, 'LineWidth', 1.5);
text(ax, S.DhBase*1e3*1.06, p0.Nch, 'baseline', 'Color', C.ink1, 'FontSize', 9, 'VerticalAlignment', 'middle');
end

function fig = plotArchitectureBreakdown(Cases, rows, ops, p0, C)
% Figure 1: stacked resistance for each configuration with its best admissible TIM.
sel = Cases(Cases.timChoice == "best admissible" & Cases.op == ops.short(1), :);
layers = {'Rjc', 'Rpcb', 'Rtim', 'R1D', 'Rsp', 'Rconv', 'Rcal'};
names  = ["R_{jc} package", "R_{PCB} board (BSC)", "R_{TIM}", "R_{1D} base", "R_{sp} spreading", ...
          "R_{conv} channels", "R_{cal} coolant rise"];
Y = sel{:, layers};
tot = sum(Y, 2);
x = (1:height(sel))';
fig = figure('Color', C.surface, 'Position', [60 60 1150 640]);
ax = axes(fig);  styleAxes(ax, C);  hold(ax, 'on');  ax.YGrid = 'on';
b = bar(ax, x, Y, 0.45, 'stacked', 'EdgeColor', C.surface, 'LineWidth', 1);
for j = 1:numel(layers), b(j).FaceColor = C.cat(j, :); end
text(ax, x, tot + 0.06, compose('%.2f', tot), 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', 'Color', C.ink2, 'FontSize', 9);
for j = 1:height(ops)
    Rlim = (p0.Tjmax - p0.Tin)/ops.qDev(j);
    yline(ax, Rlim, '--', sprintf('%s limit (%.1f W): R_{eff} \\leq %.2f K/W', ...
        ops.short(j), ops.qDev(j), Rlim), 'Color', C.ink1, 'LineWidth', 1, ...
        'LabelHorizontalAlignment', 'right', 'LabelVerticalAlignment', 'top', 'FontSize', 8);
end
tick = sel.configShort + "\newline" + rows.tick(sel.timRow);            % multi-line tick labels (TeX)
set(ax, 'XTick', x, 'XTickLabel', tick, 'TickLabelInterpreter', 'tex', 'XLim', [0.4, x(end) + 2.4], ...
    'YLim', [0, 1.12*max(tot)], 'XTickLabelRotation', 0);         % empty space on the right holds the line labels
ylabel(ax, 'Thermal resistance, junction to coolant inlet  [K/W]', 'Color', C.ink2);
lg = legend(flip(b), flip(names), 'Location', 'eastoutside', 'Box', 'off');
lg.TextColor = C.ink2;  lg.FontSize = 9;
title(ax, 'Where the resistance sits: TSC vs. BSC, each with its best admissible insulating TIM', 'Color', C.ink1);
subtitle(ax, sprintf(['Baseline channels (20 x 2 x 5 mm). Bar totals are R_{eff} [K/W]; T_j = %g \\circC + q R_{eff}. ', ...
    'IMS dielectric values are assumed.'], p0.Tin), 'Color', C.ink2);
end

function fig = plotTjVsQ(Cases, cfgs, ops, p0, C)
% Figure 2 (v2 output 1): T_j vs. heat per device for each configuration, baseline channels.
sel = Cases(Cases.timChoice == "best admissible" & Cases.op == ops.short(1), :);
qv = linspace(0, 240, 241);
fig = figure('Color', C.surface, 'Position', [60 60 1250 620]);
ax = axes(fig);  styleAxes(ax, C);  hold(ax, 'on');  ax.YGrid = 'on';
h = gobjects(height(sel), 1);
for i = 1:height(sel)
    k = find(cfgs.short == sel.configShort(i));
    h(i) = plot(ax, qv, p0.Tin + qv*sel.Reff(i), char(cfgs.lineStyle(k)), 'Color', C.cat(cfgs.colorSlot(k), :), ...
        'LineWidth', 2);
end
side = ["right", "left"];                       % keep the second label inside the axes
for j = 1:height(ops)
    xline(ax, ops.qDev(j), ':', sprintf('%s: %.1f W', ops.short(j), ops.qDev(j)), 'Color', C.ink2, ...
        'LineWidth', 1, 'LabelVerticalAlignment', 'bottom', 'LabelOrientation', 'horizontal', ...
        'LabelHorizontalAlignment', side(min(j, 2)), 'FontSize', 9);
end
yline(ax, p0.Tjmax, '--', sprintf('T_{j,max} = %g \\circC', p0.Tjmax), 'Color', C.ink1, 'LineWidth', 1, ...
    'LabelHorizontalAlignment', 'left', 'FontSize', 9);
set(ax, 'XLim', [0 240], 'YLim', [60 320]);
xlabel(ax, 'Heat per device q  [W]', 'Color', C.ink2);
ylabel(ax, 'Junction temperature T_j  [\circC]', 'Color', C.ink2);
lab = sel.configShort + ": " + sel.timShort + "\newlineR_{eff} = " + compose("%.2f", sel.Reff) + " K/W";
lg = legend(h, lab, 'Location', 'eastoutside', 'Box', 'off');  lg.TextColor = C.ink2;  lg.FontSize = 9;
title(ax, 'Junction temperature vs. heat per device at the two Simulink operating points', 'Color', C.ink1);
subtitle(ax, sprintf('Baseline channels; T_{in} = %g \\circC; q does not depend on T_j (no R_{DS(on)} feedback).', ...
    p0.Tin), 'Color', C.ink2);
end

function fig = plotTimCatalog(TimRes, rows, ops, p0, C)
% Figure 3: q_max for every TIM grid row on TSC and two BSC boards.
series = ["TSC clamped", "BSC FR-4 filled", "BSC IMS"];
nameOf = ["TSC (Q-DPAK)", "BSC, FR-4, filled vias", "BSC, IMS board"];
slot   = [1, 3, 4];
dodge  = [0, 0.2, -0.2];                         % small vertical offsets so close markers do not hide each other
y = (1:height(rows))';
fig = figure('Color', C.surface, 'Position', [60 60 1000 640]);
ax = axes(fig);  styleAxes(ax, C);  hold(ax, 'on');  ax.XGrid = 'on';
h = gobjects(numel(series), 1);
for s = 1:numel(series)
    t = TimRes(TimRes.config == series(s), :);
    col = C.cat(slot(s), :);
    h(s) = plot(ax, t.qmax_W, y + dodge(s), 'o', 'MarkerSize', 8, 'MarkerFaceColor', col, ...
        'MarkerEdgeColor', C.surface, 'LineWidth', 1.5);
    if s == 1                                       % hollow: needs per-device clamping on TSC
        hollow = t.needsPerDeviceClamping;
        plot(ax, t.qmax_W(hollow), y(hollow) + dodge(s), 'o', 'MarkerSize', 8, 'MarkerFaceColor', C.surface, ...
            'MarkerEdgeColor', col, 'LineWidth', 1.5);
    end
end
side = ["right", "left"];
for j = 1:height(ops)
    xline(ax, ops.qDev(j), '--', sprintf('%s load: %.1f W', ops.short(j), ops.qDev(j)), 'Color', C.ink1, ...
        'LineWidth', 1, 'LabelVerticalAlignment', 'top', 'LabelOrientation', 'horizontal', ...
        'LabelHorizontalAlignment', side(min(j, 2)), 'FontSize', 9);
end
lab = "#" + rows.no + "  " + rows.label;
lab(rows.no == 10) = lab(rows.no == 10) + "  (reference)";
lab(~isnan(rows.Tpc) & rows.Tpc >= p0.Tin) = lab(~isnan(rows.Tpc) & rows.Tpc >= p0.Tin) + "  *";
set(ax, 'YTick', y, 'YTickLabel', lab, 'YDir', 'reverse', 'YLim', [0.4, numel(y) + 0.6], ...
    'XLim', [0, 1.05*ops.qDev(end)], 'TickLabelInterpreter', 'none');
xlabel(ax, sprintf('q_{max}: heat per device at T_{j,max} = %g \\circC  [W]', p0.Tjmax), 'Color', C.ink2);
lg = legend(h, nameOf, 'Location', 'eastoutside', 'Box', 'off');  lg.TextColor = C.ink2;  lg.FontSize = 9;
title(ax, 'Allowable heat per device for each sourced insulating TIM (baseline channels)', 'Color', C.ink1);
subtitle(ax, {'Hollow TSC marker: laminate, needs per-device clamping; one rigid plate needs a compliant gap pad (#7-11).', ...
    sprintf('* phase change at or above T_{in} = %g \\circC: may not reflow.', p0.Tin)}, 'Color', C.ink2);
end

function fig = plotTimSensitivity(TimSens, rows, ops, p0, C)
% Figure 4: TSC, baseline channels, 1200 RPM load: gap pads vs. thickness; laminates vs. pressure.
fig = figure('Color', C.surface, 'Position', [60 60 1150 560]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
bulk = TimSens(TimSens.mode == "bulk", :);
imp  = TimSens(TimSens.mode == "imp", :);
yl = [150, max(TimSens.Tj_TSC_C) + 5];          % room below the T_j,max line for its label

ax = nexttile(tl);  styleAxes(ax, C);  hold(ax, 'on');  ax.YGrid = 'on';
t0s = unique(bulk.t0_mm);
lo = arrayfun(@(t) min(bulk.Tj_TSC_C(bulk.t0_mm == t)), t0s);
hi = arrayfun(@(t) max(bulk.Tj_TSC_C(bulk.t0_mm == t)), t0s);
fill(ax, [t0s; flipud(t0s)], [lo; flipud(hi)], C.grid, 'EdgeColor', 'none', 'FaceAlpha', 0.8);
ks = unique(bulk.k);
h = gobjects(numel(ks), 1);
for i = 1:numel(ks)
    m = bulk.k == ks(i) & bulk.deflection == 0.2 & abs(bulk.Rc_Kcm2W - 1.0) < 1e-9;
    [tt, o] = sort(bulk.t0_mm(m));  yy = bulk.Tj_TSC_C(m);  yy = yy(o);
    h(i) = plot(ax, tt, yy, '-o', 'Color', C.cat(i, :), 'LineWidth', 2, 'MarkerSize', 6, ...
        'MarkerFaceColor', C.cat(i, :), 'MarkerEdgeColor', C.surface);
end
yline(ax, p0.Tjmax, '--', sprintf('T_{j,max} = %g \\circC', p0.Tjmax), 'Color', C.ink1, 'FontSize', 9, ...
    'LabelHorizontalAlignment', 'right', 'LabelVerticalAlignment', 'bottom');
set(ax, 'XLim', [0, 2.1], 'YLim', yl);
xlabel(ax, 'Supplied pad thickness t_0  [mm]', 'Color', C.ink2);
ylabel(ax, sprintf('T_j at %.1f W per device (%s)  [\\circC]', ops.qDev(1), ops.short(1)), 'Color', C.ink2);
lg = legend(h, "k = " + compose("%.1f", ks) + " W/m-K (20 % deflection, R''_c = 1.0 K cm^2/W)", ...
    'Location', 'northwest', 'Box', 'off');
lg.TextColor = C.ink2;  lg.FontSize = 9;
title(ax, 'Gap pads (compliant: one rigid plate is OK)', 'Color', C.ink1, 'FontWeight', 'normal', 'FontSize', 10);
subtitle(ax, 'Grey band: deflection 10-30 % and R''_c 0.5-1.5 K cm^2/W', 'Color', C.ink2, 'FontSize', 9);

ax = nexttile(tl);  styleAxes(ax, C);  hold(ax, 'on');  ax.YGrid = 'on';
prods = unique(imp.product, 'stable');
h = gobjects(numel(prods), 1);
for i = 1:numel(prods)
    m = imp.product == prods(i);
    h(i) = plot(ax, imp.p_psi(m), imp.Tj_TSC_C(m), '-o', 'Color', C.cat(i, :), 'LineWidth', 2, ...
        'MarkerSize', 6, 'MarkerFaceColor', C.cat(i, :), 'MarkerEdgeColor', C.surface);
end
yline(ax, p0.Tjmax, '--', sprintf('T_{j,max} = %g \\circC', p0.Tjmax), 'Color', C.ink1, 'FontSize', 9, ...
    'LabelHorizontalAlignment', 'right', 'LabelVerticalAlignment', 'bottom');
set(ax, 'XScale', 'log', 'XTick', [10 25 50 100 200], 'XLim', [9 220], 'YLim', yl, 'XMinorTick', 'off');
xlabel(ax, 'Clamping pressure  [psi]', 'Color', C.ink2);
lg = legend(h, prods, 'Location', 'northeast', 'Box', 'off', 'Interpreter', 'none');
lg.TextColor = C.ink2;  lg.FontSize = 9;
title(ax, 'Film-backed laminates (need per-device clamping on TSC)', 'Color', C.ink1, 'FontWeight', 'normal', 'FontSize', 10);
subtitle(ax, 'Measured impedance (ASTM D5470) vs. pressure; Sil-Pad K-10 has one value', 'Color', C.ink2, 'FontSize', 9);
title(tl, sprintf('TIM sensitivity on the Q-DPAK (TSC), baseline channels, %s load', ops.short(1)), ...
    'Color', C.ink1, 'FontWeight', 'bold');
end

function fig = plotGeometryMap(S, G, rows, ops, p0, C)
% Figure 5: q_max over (D_h, N_ch) for TSC with per-device clamping and its best TIM.
kB = bestAdmissibleRow(rows, false);
Rtim = rows.Rpp(kB)/p0.Acase;                       % p0 is TSC
[X, Y] = meshgrid(S.Dh*1e3, S.Nch);
show = G.feasible & G.dP <= S.dPmaxPlot;
Z = (p0.Tjmax - p0.Tin)./(p0.Rjc + Rtim + G.Rrest);  Z(~show) = NaN;
fig = figure('Color', C.surface, 'Position', [60 60 940 640]);
ax = axes(fig);  styleAxes(ax, C);  hold(ax, 'on');
ax.Color = C.excluded;
lims = [floor(min(Z(:))), ceil(max(Z(:)))];
contourf(ax, X, Y, Z, lims(1):0.5:lims(2), 'LineStyle', 'none');
colormap(ax, C.seq);  clim(ax, lims);
styleColorbar(colorbar(ax), C, sprintf('q_{max}: heat per device at T_{j,max} = %g \\circC  [W]', p0.Tjmax));
dP = G.dP/1e3;  dP(~G.feasible) = NaN;
Re = G.Re;      Re(~show) = NaN;
haloContour(ax, X, Y, dP, S.dPbudgets/1e3, C.ink2, '%g kPa', C, ':');
haloContour(ax, X, Y, Re, [2300 4000], C.ink2, 'Re %g', C, '-.');
z = Z(show);
if any(z >= ops.qDev(1)) && any(z < ops.qDev(1))
    haloContour(ax, X, Y, Z, ops.qDev(1), C.ink1, [char(ops.short(1)) ' load (%.1f W)'], C, '-');
end
text(ax, 3.3, 54, {'infeasible:', 'wall < 0.5 mm'}, 'Color', C.ink2, 'FontSize', 9, 'HorizontalAlignment', 'center');
text(ax, 0.9, 7, {'\DeltaP > 50 kPa'}, 'Color', C.ink2, 'FontSize', 9, 'HorizontalAlignment', 'center');
text(ax, 0.97, 0.80, sprintf('%.0f %% of designs shown\ncarry the %s load', 100*mean(z >= ops.qDev(1)), ...
    ops.short(1)), 'Units', 'normalized', 'Color', C.ink1, 'FontSize', 9, 'HorizontalAlignment', 'right');
decorateMap(ax, S, G, p0, C);
xlabel(ax, 'Hydraulic diameter D_h  [mm]   (channel depth fixed at 5 mm; D_h sets the width)', 'Color', C.ink2);
ylabel(ax, 'Number of channels N_{ch}', 'Color', C.ink2);
title(ax, sprintf('Channel geometry needed for the %s load: TSC, per-device clamping, %s', ops.short(1), ...
    rows.short(kB)), 'Color', C.ink1);
subtitle(ax, sprintf('Black: %.1f W per device. Dotted: \\DeltaP. Dash-dot: flow regime. Grey: not shown.', ...
    ops.qDev(1)), 'Color', C.ink2);
end

function fig = plotTradeoff(S, G, rows, ops, p0, C)
% Figure 6: T_j at the 1200 RPM load vs. ideal pumping power (TSC, per-device clamping, best TIM).
kB = bestAdmissibleRow(rows, false);
kR = bestAdmissibleRow(rows, true);
q = ops.qDev(1);
Rtim = rows.Rpp(kB)/p0.Acase;
show = G.feasible & G.dP <= S.dPmaxPlot;
[NN, ~] = ndgrid(S.Nch, S.Dh);
Tj = p0.Tin + q*(p0.Rjc + Rtim + G.Rrest);
x = G.VdP(show);  y = Tj(show);  n = NN(show);
fig = figure('Color', C.surface, 'Position', [60 60 940 620]);
ax = axes(fig);  styleAxes(ax, C);  hold(ax, 'on');
ax.YGrid = 'on';  ax.XGrid = 'on';  ax.XMinorGrid = 'off';  ax.XMinorTick = 'off';
scatter(ax, x, y, 24, n, 'filled', 'MarkerEdgeColor', C.surface, 'LineWidth', 0.5);
colormap(ax, C.seqMarks);
styleColorbar(colorbar(ax), C, 'Number of channels N_{ch}');
[xs, o] = sort(x);  ys = y(o);
front = ys <= cummin(ys);
plot(ax, xs(front), ys(front), '-', 'Color', C.ink1, 'LineWidth', 2);
yline(ax, p0.Tjmax, '--', sprintf('T_{j,max} = %g \\circC', p0.Tjmax), 'Color', C.ink1, 'LineWidth', 1, ...
    'LabelHorizontalAlignment', 'left', 'FontSize', 9);
iNb = find(S.Nch == p0.Nch);  [~, iDb] = min(abs(S.Dh - S.DhBase));
plot(ax, G.VdP(iNb, iDb), Tj(iNb, iDb), 'o', 'MarkerSize', 9, 'MarkerFaceColor', C.ink1, ...
    'MarkerEdgeColor', C.surface, 'LineWidth', 1.5);
text(ax, G.VdP(iNb, iDb)*1.12, Tj(iNb, iDb) + 0.8, 'baseline', 'Color', C.ink1, 'FontSize', 9);
xf = xs(front);  yf = ys(front);
[~, iF] = min(abs(log(xf) - (0.6*log(min(xf)) + 0.4*log(max(xf)))));
text(ax, xf(iF), yf(iF) - 3, {'best T_j for a given', 'pumping power (front)'}, 'Color', C.ink1, ...
    'FontSize', 9, 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
set(ax, 'XScale', 'log', 'XTick', [0.1 0.2 0.5 1 2 5 10], 'XLim', [0.9*min(x), 1.1*max(x)]);
ax.XAxis.TickLabelFormat = '%g';
xlabel(ax, 'Ideal pumping power, total flow \times \DeltaP  [W]   (divide by pump efficiency for shaft power)', 'Color', C.ink2);
ylabel(ax, sprintf('T_j at %.1f W per device (%s)  [\\circC]', q, ops.short(1)), 'Color', C.ink2);
title(ax, sprintf('Thermal-hydraulic trade-off: TSC, per-device clamping, %s', rows.short(kB)), 'Color', C.ink1);
dT = q*(rows.Rpp(kR) - rows.Rpp(kB))/p0.Acase;
subtitle(ax, {sprintf('Each dot is a feasible geometry with \\DeltaP \\leq %g kPa.', S.dPmaxPlot/1e3), ...
    sprintf('With one rigid plate (best compliant pad: %s) every dot moves up %.0f \\circC.', rows.short(kR), dT)}, ...
    'Color', C.ink2);
end
