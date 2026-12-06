%% coldPlateStudy.m  (pipeline v2, 2 x 3 device cluster)
% Liquid cold plate for a 650 V SiC MOSFET (ME 397 project): bottom-side-cooled
% (BSC, IMBG65R007M2H, TO-263-7) vs. top-side-cooled (TSC, IMDQ65R007M2H, Q-DPAK).
% Both packages carry the same die. The six devices sit in the 2 x 3 cluster of the
% power board (15.1 x 21.06 mm packages, 55 x 47 mm cluster); the cold plate covers
% the cluster plus a 10 mm margin on every side. Four coolant routes are evaluated:
% two straight passes and two serpentines (U-turn, 3-pass); see change C7.
%
% Specs implemented:
%  - cold_plate_pipeline_v2.tex: network, PCB layer, Darcy-Weisbach pressure
%    drop, Sec. 9 regression.
%  - tim_grid.tex: sourced HV-insulating TIM catalog. It replaces the v2
%    Sec. 3.3 TIM table.
%  - pump_selection_spec.tex: pump curve x loop system curve -> operating flow -> T_j
%    (Sec. 8 of this script; digitized curves in pump-datasheets/pumps.csv).
% Heat load: Simulink inverter losses (Power loss.xlsx), split evenly over the
% 6 switches; see operatingPoints().
%
% Backbone (hottest device of the cluster):
%   T_j = T_in + q*R_eff
%   R_eff = R_jc + R_PCB + R_TIM + R_1D + R_sp + R_conv + R_cal   (R_PCB = 0 for TSC)
%   R_1D + R_sp + R_conv comes from one rectangular-plate spreading series for all
%   six tabs (Muzychka, Culham & Yovanovich 2003), so R_sp includes heating by the
%   neighboring devices.
%
% Limitation (by design): q does NOT depend on T_j. The v2 Sec. 2 consistency
% loop (R_DS(on) rises 1.64x from 25 to 175 C) is omitted, because the
% Simulink model is not available to re-evaluate. Real losses at a hot
% junction would be higher.
%
% Deliberate changes vs. the .tex specs (C1-C4 change no v2 regression value; C5-C7
% replace the v2 layout, so only the layout-independent v2 values are still tested):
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
%  C5  Layout: the 2 x 3 cluster of the power board replaces v2's single row of six
%      devices along the flow. Plate = cluster + 10 mm margin on every side: 75 x 67 mm
%      (2 rows of 3 along the flow) or 67 x 75 mm (3 rows of 2). Both orientations
%      are evaluated; Figures 1-10 use the one with the lower baseline T_j.
%  C6  Base spreading: Lee et al. (1995), one circular source per device strip, is
%      replaced by the rectangular flux-channel series with multiple eccentric sources
%      (Muzychka, Culham & Yovanovich, J. Electron. Packag. 125:178-185, 2003):
%      - centroid temperature of each tab (v2's conservative center value);
%      - uniform h_eff of the last row on the plate bottom (conservative upstream);
%      - position factor over the last row's segment; coolant rise counted per row.
%  C7  Coolant routes. Besides the two straight passes, serpentine routes run one pass under each
%      column of devices, joined by plenum turns in the plate's end margins: a U-turn (2 passes of
%      3 devices, 67 x 75 mm plate) and a 3-pass serpentine (3 passes of 2, 75 x 67 mm plate).
%      - N_ch/n_pass parallel channels carry the full flow in each pass;
%      - each pass re-develops, because its channels start at the plenum [A]; a bound with the
%        development continued over the whole path is reported for the key designs;
%      - dP adds an entrance K(inf) per pass and K_turn per turn [A];
%      - the coolant rise counts every device upstream along the path.
%      Figures 1-11 show the straight passes only; Figures 12-14 compare all routes.
%
% Conventions:
%  - [A] marks an assumed placeholder.
%  - SI units inside the model; mm, kPa, K-cm^2/W and degC only for printing
%    and plotting.
%
% Sec. 7 (optimization, settings in S.opt) works at the 1200 RPM load, for TSC
% with per-device clamping (the only configuration that can carry it), for each
% coolant route.
%  - It searches channel count, width, depth, base thickness and plate
%    material (Al/Cu) within machined-channel limits [A].
%  - Outputs:
%      - a Pareto front (lowest T_j vs. dP at 10 L/min);
%      - the lowest-dP design with a 10 K margin;
%      - the best case per configuration;
%      - system curves (dP and T_j vs. flow) for the pump-selection step.
%
% Sec. 8 (pump selection, settings in S.pump) takes the candidate designs of the spec from the
% route table and, for each data-sheet pump and rest-of-loop pressure drop:
%  - fits the digitized full-speed curve (quadratic, valid on the data range only);
%  - solves pump curve = cold plate (this model) + loop term by bisection;
%  - reports flow, T_j, margin and hydraulic/electrical power, with flags;
%  - ranks the admissible pumps that keep the 10 K margin, and finds the lowest speed that does.
% The curves are digitized by pump-datasheets/digitizePumpCurves.m (run separately).
%
% Sec. 3c (final design, settings in S.final) evaluates the chosen plate at its pump operating point,
% with the base thickness rounded to its as-built value. It writes the geometry, the resistance
% breakdown of every device and the whole cluster as one block with a single mean junction temperature
% (results/final_design.csv, final_design_devices.csv). The cluster rows hand the base's 1D conduction
% over the whole plate, R_1D,plate = t_b/(k W L), and the rest of the thermal stack to deliverables_v2.tex.
%
% Run from this folder:   >> coldPlateStudy
%  or headless:           matlab -batch "coldPlateStudy"
% Outputs: figures/*.png, results/*.csv, results/coldPlateStudy.mat
%   Figures 1, 7 and 15 also get a "... - report.png" copy: a short title and fewer layers, with the
%   caption material in report_plan.tex.
% Previous version (pipeline v1): v1/coldPlateStudy.m

clear; close all; clc;

%% 0) Settings -----------------------------------------------------------------
S.doRegression = true;    % v2 Sec. 9 regression + unit tests (PCB, TIM)
S.doChecks     = true;    % limit, continuity and consistency checks
S.makeFigures  = true;
S.saveOutputs  = true;
S.regTol       = 0.005;   % relative tolerance (0.5 %)

% Channel geometry sweep (channel depth H fixed; D_h sets the width)
S.Nch    = 4:75;                                     % number of channels [-] (75 x 1 mm pitch fills the 75 mm plate)
S.DhBase = 2*2e-3*5e-3/(2e-3 + 5e-3);                % baseline 2 x 5 mm channel: D_h = 20/7 mm
S.Dh     = unique([logspace(log10(0.75e-3), log10(5e-3), 60), S.DhBase]);   % [m]

S.dPbudgets = [2 5 10 20]*1e3;   % pressure-drop budgets for the summary tables [Pa]
S.dPmaxPlot = 50e3;              % [A] designs above this dP are greyed out in the plots [Pa]

% 2 x 3 device cluster of the power board and the plate around it (changes C5-C7)
S.layout.outline = [15.1e-3 21.06e-3];  % package outline [m]: side along the 3-wide direction, side along the 2-wide direction
S.layout.cluster = [55e-3 47e-3];       % cluster extent incl. gaps [m]: 3-wide direction, 2-wide direction
S.layout.margin  = 10e-3;               % [A] plate margin around the cluster on every side [m]
% Coolant routes (change C7): devices along the flow in each column (2 = rows of 3, 3 = rows of 2), and
% whether the route is a serpentine (one pass per device column). Straight routes first: Figures 1-11.
S.routes = table([2; 3; 3; 2], [false; false; true; true], 'VariableNames', {'rowsAlongFlow', 'serpentine'});
S.modes          = 100;                 % Fourier modes per direction in the spreading series

% Optimization at one operating point (Sec. 7)
S.opt.enable    = true;
S.opt.iOp       = 1;                 % operating point to optimize (1 = 1200 RPM)
S.opt.marginK   = 10;                % safety margin for the "margin pick" [K]
S.opt.lim.twMin = 0.5e-3;            % [A] machined: minimum wall between channels [m]
S.opt.lim.wMin  = 0.5e-3;            % [A] machined: minimum channel width [m]
S.opt.lim.Hmin  = 1e-3;              % [A] minimum channel depth [m]
S.opt.lim.Hmax  = 10e-3;             % [A] machined: maximum channel depth [m]
S.opt.lim.ARmax = 10;                % [A] machined: maximum depth/width
S.opt.lim.tb    = [2e-3 10e-3];      % [A] base thickness range [m]
S.opt.materials = table(["Al 6061-T6"; "Cu"], ["Al"; "Cu"], [167; 390], ...
    'VariableNames', {'name', 'short', 'k'});                       % plate materials [W/m-K]
S.opt.grid.N    = 2:75;                                            % channel counts searched (machining limit on 75 mm)
S.opt.grid.w    = logspace(log10(0.5e-3), log10(20e-3), 60);        % channel widths searched [m]
S.opt.grid.H    = linspace(1e-3, 10e-3, 19);                       % channel depths searched [m]
S.opt.GzMin     = 100;               % validity front: drop laminar designs below this Gz (Leveque range)
S.opt.dPmax     = S.dPmaxPlot;       % fronts are limited to the plotting cap [Pa]
S.opt.useFmincon = license('test', 'Optimization_Toolbox') && ~isempty(which('fmincon'));  % else fminsearch
S.opt.VdotCurve = (2:1:20)/60000;    % flows for the system curves [m^3/s]

% Pump selection (Sec. 8, pump_selection_spec.tex; needs the optimizer's picks)
S.pump.enable     = true;
S.pump.csv        = fullfile('pump-datasheets', 'pumps.csv');   % digitized curves (digitizePumpCurves.m)
S.pump.loopRef    = [0 10 20 40]*1e3;  % [A] rest of the loop (hoses, radiator, fittings) at V_ref [Pa]
S.pump.Vref       = 10/60000;          % reference flow of the quadratic loop term [m^3/s]
S.pump.etaDefault = 0.3;               % [A] pump efficiency where no current vs. flow is given
S.pump.tempMargin = 10;                % [A] rated fluid temperature >= plate outlet + this margin [K]
S.pump.sRange     = [0.1 1];           % [A] speed ratios searched for the lowest adequate speed
S.pump.designs = [ ...                 % spec Sec. 5: route, design label in the route table
    "2 rows of 3 along the flow",        "Baseline"
    "2 rows of 3 along the flow",        "Al: 10 K margin pick"
    "2 rows of 3 along the flow",        "Al: best, dP <= 5 kPa"
    "2 rows of 3 along the flow",        "Cu: 10 K margin pick"
    "2 rows of 3 along the flow",        "Cu: best, dP <= 5 kPa"
    "3 rows of 2 along the flow",        "Baseline"
    "3 rows of 2 along the flow",        "Al: 10 K margin pick"
    "U-turn: 2 passes of 3 devices",     "Baseline"
    "U-turn: 2 passes of 3 devices",     "Al: 10 K margin pick"
    "Serpentine: 3 passes of 2 devices", "Baseline"
    "Serpentine: 3 passes of 2 devices", "Al: 10 K margin pick"];
S.pump.overlayRoute = "2 rows of 3 along the flow";   % the Fig. 10 designs, drawn in Fig. 15

% Final design (Sec. 3c, deliverables.tex; needs the pump step): the chosen plate, pump and rest of the loop
S.final.route   = "2 rows of 3 along the flow";
S.final.design  = "Cu: best, dP <= 5 kPa";
S.final.pump    = "CWA50";
S.final.loopRef = 40e3;              % rest of the loop at V_ref: the worst case of S.pump.loopRef [Pa]
S.final.tbStep  = 0.1e-3;            % as-built base: the optimizer's t_b rounded to this step [m]

S.here = fileparts(mfilename('fullpath'));
if isempty(S.here), S.here = pwd; end
S.figDir = fullfile(S.here, 'figures');
S.resDir = fullfile(S.here, 'results');

%% 1) Inputs ---------------------------------------------------------------------
p0   = baselineInputs(S);       % TSC on the cluster plate (first route), regression TIM, q = 100 W
ops  = operatingPoints();       % Simulink loads per device
tcat = timCatalog();            % tim_grid.tex Sec. 8: 9 HV-insulating products
rows = timGridRows(tcat);       % tim_grid.tex Sec. 6: 11 product/condition rows
cfgs = configurations();        % 5 architecture / board / mounting cases
iRef = find(rows.no == 10);     % reference TIM: TGP 3000, 0.508 mm, 30 % (tim_grid.tex Sec. 7)

fprintf('Cold plate study, pipeline v2 with a 2 x 3 device cluster: T_in = %g C, %g L/min 50/50 WEG, T_j,max = %g C\n', ...
    p0.Tin, p0.Vdot*60000, p0.Tjmax);
fprintf('Simulink loads (total / 6 switches):\n');
for j = 1:height(ops)
    fprintf('  %-22s %7.1f W total -> q = %6.2f W per device (R_eff limit %.3f K/W)\n', ops.name(j), ...
        ops.Ptotal(j), ops.qDev(j), (p0.Tjmax - p0.Tin)/ops.qDev(j));
end

%% 2) Regression and unit tests ----------------------------------------------------
regTable = table();  unitTable = table();  sprTable = table();
if S.doRegression
    regTable  = componentTestsV2(p0, S.regTol);   % v2 Sec. 9 values of the layout-independent parts
    unitTable = unitTests(p0, tcat, S.regTol);    % R_PCB (v2 Sec. 9) and TIM catalog (tim_grid.tex Sec. 8)
    sprTable  = spreadingTests();                 % spreading series vs. the paper's tables, Eq. 32, a limit
end

%% 3) Each coolant route: checks, sweep, cases, TIM grid, optimization -----------------
nO = height(S.routes);
Rc = cell(nO, 1);
for io = 1:nO
    po = applyRoute(p0, S.routes(io, :), S);
    So = routeSettings(S, po);                % channel-count grids: multiples of the pass count
    perPass = "";
    if po.layout.nPass > 1, perPass = sprintf(' (%d per pass)', po.Nch/po.layout.nPass); end
    fprintf('\n######## %s: plate %.0f x %.0f mm, %d baseline channels%s ########\n', po.layout.label, ...
        po.Wcp*1e3, po.L*1e3, po.Nch, perPass);
    Rc{io} = runRoute(So, po, ops, tcat, rows, cfgs, iRef);
    Rc{io}.S = So;
end
% Figures 1-11 show the straight passes (unchanged). Figures 1-10 use the straight orientation with the
% lower baseline T_j (TSC, per-device clamping, first load).
straight = ~S.routes.serpentine;
Rs = Rc(straight);
TjBase = cellfun(@(r) r.Cases.Tj_C(r.Cases.configShort == "TSC clamped" & ...
    r.Cases.timChoice == "best admissible" & r.Cases.op == ops.short(1)), Rs);
[~, iBest] = min(TjBase);                    % index among the straight routes
B = Rs{iBest};
RT = routeTable(Rc, S, ops, rows, cfgs);     % key designs of every route, with the continued-development bound
printRoutes(Rc, RT, Rs{iBest}.label, ops, S);

%% 3b) Pump selection (Sec. 8, pump_selection_spec.tex) ----------------------------------
doPump = S.pump.enable && S.opt.enable;
Pump = struct();
if doPump
    tic;
    Pump = pumpStudy(S, Rc, RT, ops, cfgs, rows);
    printPumpStudy(Pump, S);
    fprintf('Pump selection: %.1f s\n', toc);
end

%% 3c) Final design: geometry and resistances at its pump operating point (deliverables.tex) --------
Final = struct();
if doPump
    Final = finalDesign(S, Pump, ops, cfgs, rows);
    printFinalDesign(Final);
end

%% 4) Figures (1-10: the better straight orientation; 11: both straight; 12-14: all routes) ---
figs = gobjects(0);  rfigs = gobjects(0);  rnames = strings(0);
if S.makeFigures
    C = vizStyle();
    figs(end+1) = plotArchitectureBreakdown(B.Cases, rows, ops, B.p0, C);
    figs(end+1) = plotTjVsQ(B.Cases, cfgs, ops, B.p0, C);
    figs(end+1) = plotTimCatalog(B.TimRes, rows, ops, B.p0, C);
    figs(end+1) = plotTimSensitivity(B.TimSens, rows, ops, B.p0, C);
    figs(end+1) = plotGeometryMap(S, B.GT, rows, ops, B.p0, C);
    figs(end+1) = plotTradeoff(S, B.GT, rows, ops, B.p0, C);
    if S.opt.enable
        figs(end+1) = plotParetoFronts(B.O, S, B.p0, C);
        figs(end+1) = plotFrontVariables(B.O, C);
        figs(end+1) = plotOptimizedBreakdown(B.O, B.p0, C);
        figs(end+1) = plotSystemCurves(B.O, B.p0, C);
    end
    figs(end+1) = plotClusterLayout(Rs, iBest, ops, C);
    figs(end+1) = plotRouteLayout(Rc, RT, ops, C);
    if S.opt.enable
        figs(end+1) = plotRouteFronts(Rc, RT, S, C);
        figs(end+1) = plotRouteBreakdown(RT, Rc, S, C);
    end
    if doPump, figs(end+1) = plotPumpOverlay(Pump, S, C); end
    % Report copies of Figures 1, 7 and 15: short titles, fewer layers (captions in report_plan.tex)
    rfigs(end+1) = plotArchitectureBreakdownReport(B.Cases, rows, ops, B.p0, C);
    rnames(end+1) = "fig1_architecture_breakdown - report";
    if S.opt.enable
        rfigs(end+1) = plotParetoFrontsReport(B.O, S, B.p0, C);
        rnames(end+1) = "fig7_pareto_fronts - report";
    end
    if doPump
        rfigs(end+1) = plotPumpOverlayReport(Pump, S, C);
        rnames(end+1) = "fig15_pump_overlay - report";
    end
end

%% 5) Save outputs (every table carries a route column) --------------------------------
if S.saveOutputs
    if ~exist(S.resDir, 'dir'), mkdir(S.resDir); end
    if ~isempty(regTable),  writetable(regTable,  fullfile(S.resDir, 'regression_v2.csv')); end
    if ~isempty(unitTable), writetable(unitTable, fullfile(S.resDir, 'unit_tests.csv')); end
    if ~isempty(sprTable),  writetable(sprTable,  fullfile(S.resDir, 'spreading_tests.csv')); end
    writetable(stackRoutes(Rc, @(r) r.Cases),   fullfile(S.resDir, 'cases.csv'));
    writetable(stackRoutes(Rc, @(r) r.Comp),    fullfile(S.resDir, 'architecture_comparison.csv'));
    writetable(stackRoutes(Rc, @(r) r.BestG),   fullfile(S.resDir, 'best_geometry.csv'));
    writetable(stackRoutes(Rc, @(r) r.TimRes),  fullfile(S.resDir, 'tim_grid_results.csv'));
    writetable(stackRoutes(Rc, @(r) r.TimSens), fullfile(S.resDir, 'tim_sensitivity.csv'));
    writetable(stackRoutes(Rc, @(r) r.DevT),    fullfile(S.resDir, 'device_temperatures.csv'));
    writetable(rows, fullfile(S.resDir, 'tim_grid_rows.csv'));
    writetable(stackRoutes(Rc, @(r) [geometryTable(r.S, r.GT); geometryTable(r.S, r.GB)]), ...
        fullfile(S.resDir, 'sweep_full.csv'));
    writetable(RT, fullfile(S.resDir, 'routes.csv'));
    if S.opt.enable
        writetable(stackRoutes(Rc, @(r) r.O.frontTable), fullfile(S.resDir, 'optimized_front.csv'));
        writetable(stackRoutes(Rc, @(r) r.O.picks),      fullfile(S.resDir, 'optimized_picks.csv'));
        writetable(stackRoutes(Rc, @(r) r.O.allConfigs), fullfile(S.resDir, 'optimized_all_configs.csv'));
        writetable(stackRoutes(Rc, @(r) r.O.sysCurves),  fullfile(S.resDir, 'system_curves.csv'));
    end
    if doPump
        writetable(Pump.fits,    fullfile(S.resDir, 'pump_fits.csv'));
        writetable(Pump.ops,     fullfile(S.resDir, 'pump_operating_points.csv'));
        writetable(Pump.ranking, fullfile(S.resDir, 'pump_ranking.csv'));
        writetable(Final.table,   fullfile(S.resDir, 'final_design.csv'));
        writetable(Final.devices, fullfile(S.resDir, 'final_design_devices.csv'));
    end
    Routes = Rc;                                      % per-route results without the search arrays
    for io = 1:nO
        if isfield(Routes{io}.O, 'D'), Routes{io}.O = rmfield(Routes{io}.O, 'D'); end
    end
    if isfield(Pump, 'designs'), Pump = rmfield(Pump, 'designs'); end   % rebuilt model inputs, not results
    save(fullfile(S.resDir, 'coldPlateStudy.mat'), 'S', 'p0', 'ops', 'tcat', 'rows', 'cfgs', ...
        'regTable', 'unitTable', 'sprTable', 'Routes', 'RT', 'iBest', 'Pump', 'Final');
    if ~isempty(figs)
        if ~exist(S.figDir, 'dir'), mkdir(S.figDir); end
        names = ["fig1_architecture_breakdown", "fig2_Tj_vs_q", "fig3_tim_catalog", ...
                 "fig4_tim_sensitivity", "fig5_geometry_map_TSC", "fig6_thermal_hydraulic_tradeoff", ...
                 "fig7_pareto_fronts", "fig8_front_design_variables", "fig9_optimized_breakdown", ...
                 "fig10_system_curves", "fig11_cluster_layout", "fig12_route_layout", ...
                 "fig13_route_fronts", "fig14_route_breakdown", "fig15_pump_overlay"];
        if ~S.opt.enable, names = names([1:6, 11, 12]); end
        for i = 1:numel(figs)
            exportgraphics(figs(i), fullfile(S.figDir, names(i) + ".png"), ...
                'Resolution', 200, 'BackgroundColor', C.surface);
        end
        for i = 1:numel(rfigs)
            exportgraphics(rfigs(i), fullfile(S.figDir, rnames(i) + ".png"), ...
                'Resolution', 200, 'BackgroundColor', C.surface);
        end
        fprintf('Saved %d figures and %d report copies to %s\n', numel(figs), numel(rfigs), S.figDir);
    end
    fprintf('Saved tables and .mat to %s\n', S.resDir);
end


%% ===========================================================================
%  Inputs
%  ===========================================================================

function p = baselineInputs(S)
% Baseline: TSC (Q-DPAK) on the 2 x 3 cluster plate (first route in S), Al, the v2 channel
% cross-section (2 x 5 mm, ~1 mm walls), v2 Sec. 8 materials and coolant. SI units; [A] = assumed.
p = struct();
% Heat load
p.q    = 100;      % [W] per device: the v2 Sec. 9 test load (cases use operatingPoints)
p.Ndev = 6;        % devices: the 2 x 3 cluster (change C5); design case = hottest device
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
p.H     = 5e-3;       % channel depth, FIXED [m] [A]
p.twMin = 0.5e-3;     % minimum wall between channels [m] [A]
p.w     = 2e-3;       % channel width [m] [A]  -> D_h = 2.857 mm
% Plate width W_cp (across the flow, FIXED: change C1), length L (along the flow) and the baseline
% channel count N_ch = round(W_cp/3 mm) (a multiple of the pass count) come from applyRoute().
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
p.Kturn   = 1.5;      % [A] per plenum turn of a serpentine route (change C7): outlet expansion, turn and inlet
                      % contraction, the same lump as K_minor. With the re-entry K(inf) about 2.75 velocity heads
                      % per turn, inside the 2.7-3.3 total loss coefficients of sharp 180-deg turns in two-pass
                      % channels (turbulent data: Metzger et al. 1984, doi:10.1115/1.3239623; Kim & Kim 2023,
                      % doi:10.3390/en16073050). No laminar or transitional data were found.
p.ks      = 0;        % equivalent sand-grain roughness [m]; 0 = hydraulically smooth
p.etaPump = 0.5;      % pump efficiency [A]
% Model options and flag thresholds
p.levequeShape = false;   % optional (fRe/16)^(1/3) shape factor on the Leveque term
p.uMax     = 3;           % [A] flag channel velocities above this [m/s]
p.pitchMax = 5e-3;        % [A] flag pitch above ~half the device size (smeared fins) [m]
% Package and layout (sets R_jc, the tab, T_j,max, the plate and the spreading-series factors)
p.arch = "TSC";  p.board = "none";
p = applyRoute(p, S.routes(1, :), S);
end

function p = applyArch(p, arch, board)
% Set the package (v2 Sec. 3.1) and the board, and the spreading-series factors of this package's
% tabs on the cluster plate (change C6).
% arch: "TSC" | "BSC";  board: "none" | "FR4" | "FR4filled" | "IMS".
pk = packageData(arch);
p.arch  = arch;
p.board = board;
p.part  = pk.part;
p.Rjc   = pk.Rjc;
p.tab   = pk.tab;
p.Acase = pk.Acase;
p.Tjmax = pk.Tjmax;
if isfield(p, 'layout'), p.mcy = spreadingFactors(p); end
end

function p = applyRoute(p, route, S)
% Plate, device positions, coolant path and baseline channel count for one coolant route (C5, C7).
p.layout = clusterLayout(route, S.layout);
p.Wcp    = p.layout.W;                  % plate width across the flow, FIXED (change C1) [m]
p.L      = p.layout.L;                  % plate length along the flow = channel length of one pass [m]
n        = p.layout.nPass;
p.Nch    = n*round(p.Wcp/(n*(p.w + 1e-3)));   % baseline: v2 cross-section, 2 x 5 mm channels, ~1 mm walls
p.modes  = S.modes;
p = applyArch(p, p.arch, p.board);      % attaches the spreading-series factors for this plate
end

function So = routeSettings(S, p)
% Channel-count grids of the sweep and the optimizer for one route: multiples of the pass count (C7).
n  = p.layout.nPass;
So = S;
So.Nch        = S.Nch(mod(S.Nch, n) == 0);
So.opt.grid.N = S.opt.grid.N(mod(S.opt.grid.N, n) == 0);
end

function lay = clusterLayout(route, Ls)
% 2 x 3 cluster of the power board (changes C5, C7). Ls.outline = package outline [side along the
% 3-wide direction, side along the 2-wide direction]; Ls.cluster = cluster extent incl. gaps;
% Ls.margin = plate margin on every side. x runs across the flow and y along it (inlet at y = 0),
% both from the plate corner. Devices are numbered row by row from y = 0: (row - 1)*nCols + col.
% route.rowsAlongFlow: devices along the flow in each column (2 or 3). route.serpentine: one pass
% under each device column, joined by plenum turns at the plate ends; pass 1 runs +y, pass 2 -y, ...
rowsAlongFlow = route.rowsAlongFlow;
o = Ls.outline;  cl = Ls.cluster;  m = Ls.margin;
pitch3 = o(1) + (cl(1) - 3*o(1))/2;              % center pitch along the 3-wide direction [m]
pitch2 = o(2) + (cl(2) - 2*o(2));                % center pitch along the 2-wide direction [m]
c3 = m + o(1)/2 + (0:2)*pitch3;                  % device centers along the 3-wide direction [m]
c2 = m + o(2)/2 + (0:1)*pitch2;                  % device centers along the 2-wide direction [m]
switch rowsAlongFlow
    case 2   % rows of 3 across the flow; the 21.06 mm package side runs along the flow
        xs = c3;  ys = c2;  lay.W = cl(1) + 2*m;  lay.L = cl(2) + 2*m;  lay.outX = o(1);  lay.outY = o(2);
    case 3   % rows of 2 across the flow; the 21.06 mm package side runs across the flow
        xs = c2;  ys = c3;  lay.W = cl(2) + 2*m;  lay.L = cl(1) + 2*m;  lay.outX = o(2);  lay.outY = o(1);
    otherwise
        error('coldPlateStudy:layout', 'rowsAlongFlow must be 2 or 3.');
end
nCols = numel(xs);  nRows = numel(ys);
[cc, rr] = ndgrid(1:nCols, 1:nRows);             % column index varies fastest
lay.col = cc(:);  lay.row = rr(:);
lay.x = reshape(xs(lay.col), [], 1);
lay.y = reshape(ys(lay.row), [], 1);
lay.rowsAlongFlow = rowsAlongFlow;  lay.nRows = nRows;  lay.nCols = nCols;
lay.longAlongY = lay.outY > lay.outX;            % the tab's long side follows the 21.06 mm package side [A]
lay.serpentine = route.serpentine;
if ~route.serpentine                             % one straight pass across the whole plate
    lay.nPass   = 1;
    lay.pass    = ones(size(lay.row));
    lay.station = lay.row;                       % order along the flow
    lay.Sseg = [(ys(end - 1) + ys(end))/2, lay.L]/lay.L;   % last row's flow segment, mid-gap to outlet (normalized)
    lay.SsegCont  = lay.Sseg;
    lay.calFactor = (lay.row - 1)*nCols + nCols/2;   % devices upstream + half of the own row (v2 Sec. 4, per row)
    lay.label = string(sprintf('%d rows of %d along the flow', nRows, nCols));
else                                             % serpentine: one pass per device column (change C7)
    lay.nPass   = nCols;
    lay.pass    = lay.col;
    up = mod(lay.pass, 2) == 1;                  % odd passes run +y, even passes -y
    lay.station = lay.row;
    lay.station(~up) = nRows + 1 - lay.row(~up); % order within the pass, along its flow
    lay.calFactor = (lay.pass - 1)*nRows + lay.station - 1/2;   % devices upstream along the path + half of its own
    sp = sort(ys);                               % stations of the last pass in its own flow coordinate
    if mod(nCols, 2) == 0, sp = sort(lay.L - ys); end
    sLast = (sp(end - 1) + sp(end))/2;           % the last station's segment starts mid-gap
    lay.Sseg     = [sLast, lay.L]/lay.L;         % nominal: each pass re-develops after its plenum
    lay.SsegCont = [(nCols - 1)*lay.L + sLast, nCols*lay.L]/(nCols*lay.L);   % bound: development continued
    if nCols == 2
        lay.label = string(sprintf('U-turn: 2 passes of %d devices', nRows));
    else
        lay.label = string(sprintf('Serpentine: %d passes of %d devices', nCols, nRows));
    end
end
lay.devFactor = 1;   % development length = devFactor*L: 1 = each pass re-develops; nPass = continued (bound)
end

function pk = packageData(arch)
% v2 Sec. 3.1 (datasheets). Cooling-face (tab) sizes are E1 x D1 from the outline drawings [A],
% listed as [long side, short side].
switch arch
    case "TSC"   % top drain tab faces the TIM and cold plate; PCB not in the main path
        pk.part = "IMDQ65R007M2H (Q-DPAK)";  pk.Rjc = 0.16;  pk.tab = [12.01e-3 10.33e-3];
    case "BSC"   % drain tab soldered to the PCB; heat crosses the board
        pk.part = "IMBG65R007M2H (TO-263-7)";  pk.Rjc = 0.19;  pk.tab = [9.5e-3 6.0e-3];
end
pk.Acase = prod(pk.tab);   % cooling-face area [m^2]
pk.Tjmax = 175;            % [C], both datasheets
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
% Junction-to-coolant network for ONE design point: every device of the cluster; the hottest sets R_eff.
g = channelGeometry(p);
r = g;
if ~g.feasible, return; end              % C4: no fin calculation for t_w < t_w,min

c  = channelFlowNu(p, g);                % Re, regime, Nu, h (plate mean and last row)
fn = finEfficiency(p, g, c.hN);          % walls as fins at the last row's h
hd = pressureDrop(p, g, c);
pc = pcbResistance(p.board, p.pcb);
th = thermalStack(p, g, c, fn.heff, pc);
r  = mergeStructs(r, c, fn, hd, th);

r.Tj     = p.Tin + p.q*r.Reff;           % junction temperature [C]
r.qmax   = (p.Tjmax - p.Tin)/r.Reff;     % heat per device that puts T_j at T_j,max [W]
r.TinMax = p.Tjmax - p.q*r.Reff;         % hottest coolant inlet that keeps T_j <= T_j,max [C]
r.TmN    = p.Tin + p.q*r.Rcal;           % bulk coolant at the hottest device [C]
r.Tout   = p.Tin + p.Ndev*p.q/(c.mdot*p.cp);   % plate outlet [C]

% Plate-level check value: uniform heating, mean h, total plate heat
fBar      = finEfficiency(p, g, c.hbar);
r.hEffBar = fBar.heff;
r.NTU     = fBar.heff*p.Wcp*p.L/(c.mdot*p.cp);
r.Rplate  = 1/(c.mdot*p.cp*(1 - exp(-r.NTU)));

% Flags (C4)
r.flagLowGz  = c.regimeCode == 1 && c.Gz < 100;   % Leveque less accurate below Gz ~ 100
r.flagThDev  = c.regimeCode == 1 && developLength(p) > c.Lt;   % laminar flow thermally developed
r.flagHighU  = c.u > p.uMax;
r.flagCoarse = g.pitch > p.pitchMax;
end

function A = timArea(p)
% A_TIM: the Q-DPAK tab for TSC; the drain pad for BSC (conservative, no board spreading).
if p.arch == "TSC", A = p.Acase; else, A = p.pcb.Apad; end
end

function L = developLength(p)
% Length over which the thermal boundary layer develops: one pass when every pass re-develops after
% its plenum (nominal), the whole path for the continued-development bound (change C7).
L = p.layout.devFactor*p.L;
end

function p = continuedDevelopment(p)
% Bound for a serpentine route (change C7): the boundary layer keeps developing through the turns,
% over the whole path n_pass*L, with the last station's segment of that path. Hydraulics unchanged.
p.layout.devFactor = p.layout.nPass;
p.layout.Sseg      = p.layout.SsegCont;
end

function g = channelGeometry(p)
% N_ch rectangular channels w x H across a plate of FIXED width W_cp (C1); N_ch/n_pass of them in
% parallel in each pass of a serpentine route (C7).
g.Nch   = p.Nch;
g.Npar  = p.Nch/p.layout.nPass;           % parallel channels carrying the full flow [-]
g.w     = p.w;
g.H     = p.H;
g.Ac    = p.w*p.H;                        % flow area of one channel [m^2]
g.P     = 2*(p.w + p.H);                  % wetted perimeter of one channel [m]
g.Dh    = 4*g.Ac/g.P;                     % hydraulic diameter [m]
g.epsCh = min(p.w, p.H)/max(p.w, p.H);    % channel aspect ratio (<= 1)
g.pitch = p.Wcp/p.Nch;
g.tw    = g.pitch - p.w;                  % wall (fin) thickness [m]
g.feasible = g.tw >= p.twMin - 1e-12 && mod(p.Nch, p.layout.nPass) == 0;
g.Atim  = timArea(p);                     % TIM area [m^2]
g.Asrc  = g.Atim;                         % heat source area for the base spreading (v2 Sec. 3.4)
g.Ap    = p.Wcp*p.L/p.Ndev;               % plate area per device; splits R_1D and R_conv [m^2]
end

function c = channelFlowNu(p, g)
% Flow, regime and mean Nusselt numbers (v2 Sec. 4), with changes C2 and C7 (N_par channels in
% parallel; development over one pass, or over the whole path for the bound).
c.mdot = p.rho*p.Vdot;
c.u    = p.Vdot/(g.Npar*g.Ac);            % mean channel velocity [m/s]
c.Re   = 4*c.mdot/(p.mu*g.Npar*g.P);      % = rho*u*D_h/mu
c.Pr   = p.mu*p.cp/p.kf;
Ld     = developLength(p);                % development length [m] (= L for a straight pass)
c.Gz   = g.Dh*c.Re*c.Pr/Ld;
c.NuFd = nuFd(g.epsCh);                   % Shah & London, H1
c.SN   = positionFactor(p.layout.Sseg(1), p.layout.Sseg(2));   % last row, local h ~ x^(-1/3)
if p.levequeShape, shape = (fReFanning(g.epsCh)/16)^(1/3); else, shape = 1; end
ReL = 2300;  ReT = 4000;
if c.Re < ReL
    c.regimeCode = 1;  c.gamma = 0;
    c.Lh = 0.05*c.Re*g.Dh;  c.Lt = c.Lh*c.Pr;
    [c.NuMean, c.NuDev] = nuLaminar(c.Re, c.Pr, g.Dh, Ld, c.NuFd, c.SN, shape);
elseif c.Re < ReT
    c.regimeCode = 2;  c.gamma = (c.Re - ReL)/(ReT - ReL);
    c.Lh = 10*g.Dh;  c.Lt = 10*g.Dh;
    [NmL, NdL] = nuLaminar(ReL, c.Pr, g.Dh, Ld, c.NuFd, c.SN, shape);
    NuT = nuGnielinski(ReT, c.Pr, g.Dh, Ld, p.ks);
    c.NuMean = (1 - c.gamma)*NmL + c.gamma*NuT;      % Gnielinski (2013) blend
    c.NuDev  = (1 - c.gamma)*NdL + c.gamma*NuT;      % C2
else
    c.regimeCode = 3;  c.gamma = 1;
    c.Lh = 10*g.Dh;  c.Lt = 10*g.Dh;
    c.NuMean = nuGnielinski(c.Re, c.Pr, g.Dh, Ld, p.ks);
    c.NuDev  = c.NuMean;                             % S = 1 outside the laminar branch
end
c.S    = c.NuDev/c.NuMean;                % effective position factor
c.hbar = c.NuMean*p.kf/g.Dh;              % plate-mean h on the wetted surface [W/m^2-K]
c.hN   = c.NuDev*p.kf/g.Dh;               % h at the last row [W/m^2-K]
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

function S = positionFactor(x1, x2)
% Mean h over the flow segment [x1, x2] (normalized by L), relative to the plate mean, for
% h ~ x^(-1/3) from the plate inlet (v2 Sec. 4; the last of N equal segments is [1 - 1/N, 1]).
S = (x2^(2/3) - x1^(2/3))/(x2 - x1);
end

function fn = finEfficiency(p, g, h)
% Channel walls as straight fins, adiabatic tip at the lid (lid area neglected; conservative).
fn.mf   = sqrt(2*h/(p.kcp*g.tw));
fn.etaF = tanh(fn.mf*g.H)/(fn.mf*g.H);
fn.heff = h*(g.w + 2*fn.etaF*g.H)/(g.w + g.tw);
end

function hd = pressureDrop(p, g, c)
% v2 Sec. 5: dP = (f_D*L/D_h + K(inf) + K_minor)*rho*u^2/2, with change C3. A serpentine route (C7)
% has n_pass passes of length L, each re-developing after its plenum, and n_pass - 1 turns:
% dP = (f_D*n_pass*L/D_h + n_pass*K(inf) + K_minor + (n_pass - 1)*K_turn)*rho*u^2/2.
% "MY": Muzychka-Yovanovich apparent friction (developing laminar flow, per pass),
% which already contains the entrance effect, so K(inf) is not added.
n     = p.layout.nPass;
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
hd.dPfric  = hd.fD*(n*p.L/g.Dh)*qdyn;     % channel friction over every pass [Pa]
hd.dPent   = n*Kent*qdyn;                 % entrance of every pass [Pa]
hd.dPminor = p.Kminor*qdyn;               % manifolds etc. [Pa]
hd.dPturn  = (n - 1)*p.Kturn*qdyn;        % plenum turns of a serpentine route [Pa]
hd.dPch    = hd.dPfric + hd.dPent;        % channels only
hd.dP      = hd.dPch + hd.dPminor + hd.dPturn;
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
% Conduction stack + convection + caloric resistance for every device of the cluster; the hottest
% device sets R_eff (v2 Secs. 1, 3, 4 with changes C5, C6).
th.Rjc   = p.Rjc;
th.Rpcb  = pc.R;
th.Rtim  = p.RppTIM/g.Atim;
theta    = mcyEval(p.mcy, p.tb, p.kcp, heff);     % base + channels at each tab centroid, all six at 1 W [K/W]
RcalDev  = p.layout.calFactor/(c.mdot*p.cp);       % coolant rise at each device [K/W]
devRrest = theta + RcalDev;                        % cold-plate part of each device
[th.Rrest, th.iHot] = max(devRrest);
th.R1D   = p.tb/(p.kcp*g.Ap);                      % uniform-flow part of the series (MCY Eq. 28), per device
th.Rconv = 1/(heff*g.Ap);
th.Rsp   = theta(th.iHot) - th.R1D - th.Rconv;     % spreading, including heating by the neighbors
th.Rcal  = RcalDev(th.iHot);
th.Reff  = th.Rjc + th.Rpcb + th.Rtim + th.Rrest;
th.phiTIM = th.Rtim/th.Reff;
th.devTheta = theta;  th.devRcal = RcalDev;  th.devRrest = devRrest;
th.pcb   = pc;
end

function sp = spreadingLee(h, k, r1, r2, t)
% Lee et al. (1995) spreading resistance, centre (maximum) value. Since change C6 it is used only
% for an information line in modelChecks. Same formula as calcRsp in GUI 11_10_26/calcThermResis.m.
sp.ratio  = r1/r2;
sp.tau    = t/r2;
sp.lambda = pi + 1/(sqrt(pi)*sp.ratio);
sp.Bi     = h*r2/k;
x         = sp.lambda/sp.Bi;
sp.Phi    = (tanh(sp.lambda*sp.tau) + x)/(1 + x*tanh(sp.lambda*sp.tau));
sp.Rsp    = (1 - sp.ratio)*sp.Phi/(pi*k*r1);
end

function pc = spreadingFactors(p)
% Geometric factors of the spreading series for this package's tabs on the cluster plate: unit heat
% per device, centroid of each tab (change C6).
lay = p.layout;
if lay.longAlongY, c = p.tab(2);  d = p.tab(1); else, c = p.tab(1);  d = p.tab(2); end
n = numel(lay.x);
src = struct('Q', ones(n, 1), 'c', c*ones(n, 1), 'd', d*ones(n, 1), 'X', lay.x, 'Y', lay.y);
pc = mcyPrecompute(p.Wcp, p.L, src, p.modes, "centroid");
end

function pc = mcyPrecompute(a, b, src, M, kind)
% Geometric part of the rectangular flux-channel series of Muzychka, Culham & Yovanovich (2003):
% the Fourier coefficients of Eqs. 20, 22 and 24 without the factor 1/(k phi), superposed over the
% sources (Eqs. 37-41) and evaluated at every source as a target, at its centroid (Eq. 38,
% kind "centroid") or as the mean over its area (Eq. 41, kind "mean"). Plate a (x) by b (y); sources
% src.Q, c (x size), d (y size), X, Y (centroid from the plate corner). M modes per direction; modes
% whose coefficients cancel (odd modes of a symmetric layout) are dropped.
lam = (1:M)'*pi/a;  del = (1:M)'*pi/b;
[LL, DD] = ndgrid(lam, del);  BB = sqrt(LL.^2 + DD.^2);
nS = numel(src.Q);
am = zeros(M, nS);  an = zeros(M, nS);  amn = zeros(M*M, nS);
for s = 1:nS
    Q = src.Q(s);  c = src.c(s);  d = src.d(s);  X = src.X(s);  Y = src.Y(s);
    am(:, s) = 2*Q*(sin((2*X + c)/2*lam) - sin((2*X - c)/2*lam))./(a*b*c*lam.^2);           % Eq. 20
    an(:, s) = 2*Q*(sin((2*Y + d)/2*del) - sin((2*Y - d)/2*del))./(a*b*d*del.^2);           % Eq. 22
    G = (cos(lam*X).*sin(lam*c/2))*(cos(del*Y).*sin(del*d/2)).';
    amn(:, s) = reshape(16*Q*G./(a*b*c*d*BB.*LL.*DD), [], 1);                               % Eq. 24
end
sm = sum(am, 2);  sn = sum(an, 2);  smn = sum(amn, 2);
Pm = zeros(M, nS);  Pn = zeros(M, nS);  Pmn = zeros(M*M, nS);
for i = 1:nS
    switch kind
        case "centroid"
            em = cos(lam*src.X(i));  en = cos(del*src.Y(i));
        case "mean"
            em = 2*cos(lam*src.X(i)).*sin(lam*src.c(i)/2)./(lam*src.c(i));
            en = 2*cos(del*src.Y(i)).*sin(del*src.d(i)/2)./(del*src.d(i));
    end
    Pm(:, i)  = sm.*em;
    Pn(:, i)  = sn.*en;
    Pmn(:, i) = smn.*reshape(em*en.', [], 1);
end
Z = [lam; del; BB(:)];  P = [Pm; Pn; Pmn];
keep = max(abs(P), [], 2) > 1e-12*max(abs(P(:)));
pc = struct('Z', Z(keep), 'P', P(keep, :), 'Qsum', sum(src.Q), 'ab', a*b, 'nModes', nnz(keep));
end

function theta = mcyEval(pc, t, k, h)
% Temperature excess over the sink at each target [K for the source heats in pc]: the uniform-flow
% part (MCY Eq. 28) plus the spreading terms with phi of Eq. 18, written with tanh for stability.
Hk  = h/k;
th  = tanh(pc.Z*t);
phi = (pc.Z.*th + Hk)./(pc.Z + Hk*th);
theta = pc.Qsum*(t/k + 1/h)/pc.ab + (pc.P.'*(1./phi))/k;
end


%% ===========================================================================
%  Regression, unit tests and checks
%  ===========================================================================

function T = componentTestsV2(p0, tol)
% v2 Sec. 9 values of the layout-independent parts, from the component functions with the v2 inputs:
% TSC, 20 channels of 2 x 5 mm on a 60 mm x 150 mm plate, t_b 3 mm, Al, regression TIM, q = 100 W.
% (Since changes C5-C6 the whole-model v2 values no longer apply: the layout is the 2 x 3 cluster.)
pv = applyArch(p0, "TSC", "none");
pv.Nch = 20;  pv.w = 2e-3;  pv.H = 5e-3;  pv.L = 150e-3;  pv.Wcp = 60e-3;  pv.tb = 3e-3;  pv.kcp = 167;
pv.layout.Sseg = [5/6 1];                        % last of six equal segments: v2's S_6
g   = channelGeometry(pv);
c   = channelFlowNu(pv, g);
fn  = finEfficiency(pv, g, c.hN);
hd  = pressureDrop(pv, g, c);
pMY = pv;  pMY.frictionModel = "MY";
hMY = pressureDrop(pMY, g, c);
ref = { ...
    "Re",                                         c.Re,              1962
    "Pr",                                         c.Pr,              10.48
    "Gz",                                         c.Gz,              392
    "L_h [m]",                                    c.Lh,              0.280
    "L_t [m]",                                    c.Lt,              2.94
    "Nu_fd",                                      c.NuFd,            4.48
    "Nu_lam (plate mean)",                        c.NuMean,          14.3
    "h_bar [W/m2K]",                              c.hbar,            2097
    "S_6 (last of six equal segments)",           c.SN,              0.687
    "h_6 [W/m2K]",                                c.hN,              1440
    "eta_f (at h_6)",                             fn.etaF,           0.877
    "h_eff,6 [W/m2K]",                            fn.heff,           5170
    "A_case [cm2]",                               g.Atim*1e4,        1.24
    "R_TIM [K/W]",                                pv.RppTIM/g.Atim,  0.484
    "f_D",                                        hd.fD,             0.0334
    "dP friction [Pa]",                           hd.dPfric,         632
    "dP entrance [Pa]",                           hd.dPent,          451
    "dP minor [Pa]",                              hd.dPminor,        541
    "dP total [Pa]",                              hd.dP,             1623
    "ideal Vdot*dP [W]",                          hd.VdP,            0.271
    "channels-only dP, Darcy-Weisbach [Pa]",      hd.dPch,           1082
    "channels-only dP, Muzychka-Yovanovich [Pa]", hMY.dPch,          1028};
T = compareTable(ref, tol, 'v2 Sec. 9 component values (layout-independent parts)');
end

function T = spreadingTests()
% Spreading series checks against Muzychka, Culham & Yovanovich (2003): case 1a (Table 1) and
% case 2 (Table 4) with 50 terms as in the paper, the central-source closed form (Eq. 32), and a
% source covering the whole plate (no spreading: the uniform-flow value of Eq. 28).
mm = 1e-3;  Tf = 25;
fprintf('\n=== Spreading series tests (Muzychka, Culham & Yovanovich 2003) ===\n');
name = strings(0, 1);  model = zeros(0, 1);  ref = zeros(0, 1);  tol = zeros(0, 1);
% Case 1a: 300 x 300 x 10 mm plate, k = 10 W/m-K, h = 10 W/m^2-K; two 25 x 25 mm sources (10 W, 15 W)
s = struct('Q', [10; 15], 'c', [25; 25]*mm, 'd', [25; 25]*mm, 'X', [90; 210]*mm, 'Y', [90; 210]*mm);
cen = Tf + mcyEval(mcyPrecompute(0.3, 0.3, s, 50, "centroid"), 10*mm, 10, 10);
avg = Tf + mcyEval(mcyPrecompute(0.3, 0.3, s, 50, "mean"), 10*mm, 10, 10);
name  = [name; "case 1a, source 1 centroid [C]"; "case 1a, source 1 mean [C]"; ...
         "case 1a, source 2 centroid [C]"; "case 1a, source 2 mean [C]"];
model = [model; cen(1); avg(1); cen(2); avg(2)];
ref   = [ref; 84.97; 80.56; 108.43; 101.81];
tol   = [tol; 0.1; 0.1; 0.1; 0.1];
% Case 2: 50 x 50 x 10 mm baseplate, k = 150 W/m-K, effective h = 400 W/m^2-K, T_f = 25 C (as in the
% other cases); four 10 x 10 mm sources of 10, 25, 20 and 15 W
s = struct('Q', [10; 25; 20; 15], 'c', 10*mm*ones(4, 1), 'd', 10*mm*ones(4, 1), ...
    'X', [12.5; 37.5; 12.5; 37.5]*mm, 'Y', [12.5; 12.5; 37.5; 37.5]*mm);
cen = Tf + mcyEval(mcyPrecompute(0.05, 0.05, s, 50, "centroid"), 10*mm, 150, 400);
avg = Tf + mcyEval(mcyPrecompute(0.05, 0.05, s, 50, "mean"), 10*mm, 150, 400);
refC = [97.40; 103.82; 101.28; 99.94];  refM = [96.85; 102.33; 100.10; 99.07];
for i = 1:4
    name  = [name; sprintf("case 2, source %d centroid [C]", i); sprintf("case 2, source %d mean [C]", i)]; %#ok<AGROW>
    model = [model; cen(i); avg(i)];                                                                    %#ok<AGROW>
    ref   = [ref; refC(i); refM(i)];                                                                    %#ok<AGROW>
    tol   = [tol; 0.1; 0.1];                                                                            %#ok<AGROW>
end
% Central source: the general series (mean) vs. the closed form Eq. 32; 12 x 12 mm on 60 x 60 x 3 mm
a = 60*mm;  c = 12*mm;  t = 3*mm;  k = 167;  h = 5000;
s = struct('Q', 1, 'c', c, 'd', c, 'X', a/2, 'Y', a/2);
Rs   = mcyEval(mcyPrecompute(a, a, s, 100, "mean"), t, k, h) - (t/k + 1/h)/a^2;
Rs32 = centralSourceRs(c/2, c/2, a/2, a/2, t, k, h, 100);
name = [name; "central source: R_s general / R_s Eq. 32"];  model = [model; Rs/Rs32];  ref = [ref; 1];  tol = [tol; 1e-3];
% Uniform-flow limit: a source covering the whole plate gives the one-dimensional value
s  = struct('Q', 1, 'c', a, 'd', a, 'X', a/2, 'Y', a/2);
th = mcyEval(mcyPrecompute(a, a, s, 100, "centroid"), t, k, h);
name = [name; "whole-plate source: theta / theta_1D"];  model = [model; th/((t/k + 1/h)/a^2)];  ref = [ref; 1];  tol = [tol; 1e-9];
err  = abs(model - ref);
pass = err <= tol;
T = table(name, model, ref, err, tol, pass, ...
    'VariableNames', {'quantity', 'model', 'reference', 'abs_error', 'tolerance', 'pass'});
for i = 1:height(T)
    checkLine(sprintf('%s: %.4g (reference %.4g)', T.quantity(i), T.model(i), T.reference(i)), ...
        T.abs_error(i), T.tolerance(i));
end
if all(pass)
    fprintf('  PASS: all %d spreading tests.\n', height(T));
else
    error('coldPlateStudy:spreading', '%d of %d spreading tests failed (see above).', nnz(~pass), height(T));
end
end

function Rs = centralSourceRs(A, B, Cc, Dd, t, k, h, M)
% Spreading resistance of a central source (half-widths A, B) on a plate (half-widths Cc, Dd):
% Muzychka, Culham & Yovanovich (2003) Eq. 32 (after Yovanovich et al. 1999); its phi (Eq. 33) is
% the reciprocal of Eq. 18.
dm = (1:M)'*pi/Cc;  ln = (1:M)'*pi/Dd;
phi33 = @(z) (z + h/k*tanh(z*t))./(z.*tanh(z*t) + h/k);
[DM, LN] = ndgrid(dm, ln);  BE = sqrt(DM.^2 + LN.^2);
Rs = sum(sin(A*dm).^2./dm.^3.*phi33(dm))/(2*A^2*Cc*Dd*k) ...
   + sum(sin(B*ln).^2./ln.^3.*phi33(ln))/(2*B^2*Cc*Dd*k) ...
   + sum(sin(A*DM(:)).^2.*sin(B*LN(:)).^2./(DM(:).^2.*LN(:).^2.*BE(:)).*phi33(BE(:)))/(A^2*B^2*Cc*Dd*k);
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
% Limit, continuity, consistency, spreading-series and coolant-path checks for one route; error() if
% any fails.
fprintf('\n=== Model checks (%s) ===\n', p0.layout.label);
ok = true;
% (a) Duct limits
ok = checkLine('Nu_fd, square duct = 3.61',      abs(nuFd(1)/3.61 - 1),  0.005) && ok;
ok = checkLine('Nu_fd, parallel plates = 8.235', abs(nuFd(0)/8.235 - 1), 1e-9)  && ok;
ok = checkLine('(fRe)_D, square duct = 56.91',   abs(4*fReFanning(1)/56.91 - 1), 0.005) && ok;
% (b) Continuity across the regime boundaries (changes C2, C3)
for chk = [20 2300; 8 4000]'
    ReB = chk(2);  N = continuityN(p0, ReB, chk(1));
    DhB = DhAtRe(p0, N, ReB);
    a = evalGeom(p0, N, DhB*(1 + 1e-4));
    b = evalGeom(p0, N, DhB*(1 - 1e-4));
    step = max(abs([b.heff/a.heff, b.dP/a.dP, b.Reff/a.Reff] - 1));
    ok = checkLine(sprintf('continuity at Re = %d (N = %d, D_h = %.2f mm): max step', ReB, N, DhB*1e3), ...
        step, 0.02) && ok;
end
% (c) Energy balance and plate-level consistency
ok = checkLine('energy balance: mdot*cp*(T_out - T_in) = N_dev*q', ...
    abs(r0.mdot*p0.cp*(r0.Tout - p0.Tin)/(p0.Ndev*p0.q) - 1), 1e-9) && ok;
Rapprox = 1/(r0.hEffBar*p0.Wcp*p0.L) + 1/(2*r0.mdot*p0.cp);
ok = checkLine('R_plate vs. its small-NTU approximation', abs(r0.Rplate/Rapprox - 1), 0.01) && ok;
% (d) Spreading series on the cluster: mirror symmetry and convergence (change C6)
lay = p0.layout;  th = r0.devTheta;  n = numel(th);
mirX = arrayfun(@(i) find(abs(lay.x - (p0.Wcp - lay.x(i))) < 1e-9 & abs(lay.y - lay.y(i)) < 1e-9), (1:n)');
mirY = arrayfun(@(i) find(abs(lay.y - (p0.L - lay.y(i))) < 1e-9 & abs(lay.x - lay.x(i)) < 1e-9), (1:n)');
ok = checkLine('spreading: mirror-image devices have equal temperatures', ...
    max(abs([th - th(mirX); th - th(mirY)])./[th; th]), 1e-9) && ok;
% Truncation: the high modes do not depend on h or t_b (phi -> 1 once zeta*t >> 1), so the error is a
% fixed temperature offset per plate and tab layout; it is checked in kelvin at the test load.
p2 = p0;  p2.modes = 2*p0.modes;  p2 = applyArch(p2, p2.arch, p2.board);
r2 = coldPlateModel(p2);
ok = checkLine(sprintf('spreading: %d vs. %d modes, hottest device T_j at %g W [K]', p0.modes, p2.modes, p0.q), ...
    p0.q*abs(r0.Rrest - r2.Rrest), 0.1) && ok;
% (e) Information only: Lee et al. (1995, circular source) for one centered tab on the same plate
src = struct('Q', 1, 'c', p0.tab(1), 'd', p0.tab(2), 'X', p0.Wcp/2, 'Y', p0.L/2);
Rs  = mcyEval(mcyPrecompute(p0.Wcp, p0.L, src, p0.modes, "centroid"), p0.tb, p0.kcp, r0.heff) ...
      - (p0.tb/p0.kcp + 1/r0.heff)/(p0.Wcp*p0.L);
lee = spreadingLee(r0.heff, p0.kcp, sqrt(r0.Atim/pi), sqrt(p0.Wcp*p0.L/pi), p0.tb);
fprintf('  info: one centered tab on this plate: R_s = %.4f K/W (rectangular series, centroid) vs. %.4f K/W (Lee, center)\n', ...
    Rs, lee.Rsp);
% (f) Serpentine routes (change C7): with development continued through the turns, the folded path
% must equal one straight pass of the same length and channels; the devices must be in series.
if lay.nPass > 1
    np = lay.nPass;
    pf = continuedDevelopment(p0);                          % folded path, development continued
    pu = pf;  pu.Wcp = p0.Wcp/np;  pu.L = np*p0.L;  pu.Nch = p0.Nch/np;
    pu.layout.nPass = 1;  pu.layout.devFactor = 1;          % unfolded: one straight pass (same segment)
    gf = channelGeometry(pf);  cf = channelFlowNu(pf, gf);  ff = finEfficiency(pf, gf, cf.hN);  hf = pressureDrop(pf, gf, cf);
    gu = channelGeometry(pu);  cu = channelFlowNu(pu, gu);  fu = finEfficiency(pu, gu, cu.hN);  hu = pressureDrop(pu, gu, cu);
    va = [cf.Re, cf.Gz, cf.NuDev, cf.hN, ff.heff, hf.dPfric, hf.dPent/np];
    vb = [cu.Re, cu.Gz, cu.NuDev, cu.hN, fu.heff, hu.dPfric, hu.dPent];
    ok = checkLine(sprintf('%d passes = one straight pass of %.0f mm (%d channels): Re, Gz, Nu, h, h_eff, dP', ...
        np, pu.L*1e3, pu.Nch), max(abs(va./vb - 1)), 1e-12) && ok;
    pathOK = max(abs(sort(lay.calFactor(:)).' - ((1:numel(lay.calFactor)) - 1/2))) < 1e-12;
    for k = 1:np                                            % stations follow the alternating pass direction
        i = find(lay.pass == k);
        [~, o] = sort(lay.y(i));
        if mod(k, 2) == 0, o = flip(o); end
        pathOK = pathOK && isequal(lay.station(i(o)), (1:numel(i))');
    end
    ok = checkLine('coolant path: all devices in series, passes alternate direction', double(~pathOK), 0) && ok;
end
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
% D_h (at fixed depth H) that puts the flow exactly at Re for N channels (N/n_pass in parallel).
P  = 4*p.rho*p.Vdot/(p.mu*(N/p.layout.nPass)*Re);
w  = P/2 - p.H;
Dh = 4*w*p.H/P;
end

function N = continuityN(p, Re, N0)
% Channel count for a continuity check at Re: the smallest multiple of n_pass, from N0 up, whose
% walls stay >= 1.05 t_w,min (a straight pass keeps N0 = 20 and 8).
n = p.layout.nPass;
N = n*ceil(N0/n);
while true
    w = widthFromDh(DhAtRe(p, N, Re), p.H);
    if w <= 0, error('coldPlateStudy:checks', 'No feasible channel count for the continuity check at Re = %g.', Re); end
    if p.Wcp/N - w >= 1.05*p.twMin, break; end
    N = N + n;
end
end

function r = evalGeom(p, N, Dh)
p.Nch = N;  p.w = widthFromDh(Dh, p.H);
r = coldPlateModel(p);
end

function w = widthFromDh(Dh, H)
% Channel width giving D_h at fixed depth H: D_h = 2wH/(w + H), valid for D_h < 2H.
w = Dh.*H./(2*H - Dh);
end


%% ===========================================================================
%  Cases, sweeps and tables
%  ===========================================================================

function Rr = runRoute(S, p0, ops, tcat, rows, cfgs, iRef)
% Checks, geometry sweep, architecture cases, TIM grid and optimization for one coolant route.
r0 = coldPlateModel(p0);                      % baseline point: TSC, regression TIM, q = 100 W
if S.doChecks, modelChecks(p0, r0); end
tic;
GT = runGeometrySweep(S, applyArch(p0, "TSC", "none"));
GB = runGeometrySweep(S, applyArch(p0, "BSC", "FR4"));
fprintf('\nGeometry sweep: %d geometries x 2 architectures; %d feasible; %.2f s\n', ...
    numel(GT.feasible), nnz(GT.feasible), toc);
iNb = find(S.Nch == p0.Nch);
[~, iDb] = min(abs(S.Dh - S.DhBase));
assert(abs(GT.Rrest(iNb, iDb) - r0.Rrest) <= 1e-9*r0.Rrest, 'coldPlateStudy:sweep', ...
    'Sweep baseline point does not match the baseline model point.');
Cases = runCases(p0, cfgs, rows, ops, iRef);
Comp  = architectureComparison(Cases, cfgs, ops);
BestG = bestGeometryTable(S, GT, GB, p0, cfgs, rows, ops, iNb, iDb);
printCases(Cases, Comp, BestG, cfgs, ops, p0);
TimRes  = timGridResults(p0, cfgs, rows, ops);
TimSens = timSensitivity(p0, tcat, ops);
printTimSummary(TimRes, cfgs, rows, ops, p0);
DevT = deviceTemperatures(p0, cfgs, rows, ops);
O = struct();
if S.opt.enable
    tic;
    O = runOptimization(S, p0, cfgs, rows, ops, GT, BestG);
    printOptimization(O, S, p0);
    fprintf('Optimization: %.1f s\n', toc);
end
Rr = struct('label', p0.layout.label, 'p0', p0, 'r0', r0, 'GT', GT, 'GB', GB, 'iNb', iNb, 'iDb', iDb, ...
    'Cases', Cases, 'Comp', Comp, 'BestG', BestG, 'TimRes', TimRes, 'TimSens', TimSens, 'DevT', DevT, 'O', O);
end

function T = routeTable(Rc, S, ops, rows, cfgs)
% Key designs of every coolant route (change C7) at the optimization load, TSC with per-device clamping
% and its best admissible TIM: the baseline channels and, with the optimizer, the Al and Cu margin
% picks and the best designs within 5 kPa and within the dP cap. Serpentine routes are re-evaluated,
% at the same design, with the development continued through the turns (the bound).
q  = ops.qDev(S.opt.iOp);
iP = find(cfgs.short == "TSC clamped");
cells = {};
for io = 1:numel(Rc)
    R = Rc{io};  p0 = R.p0;  lay = p0.layout;
    up = upstreamResistance(p0, cfgs, rows, iP);
    list = routeDesignList(R, S);
    for j = 1:size(list, 1)
        p = applyArch(p0, "TSC", "none");  p.kcp = list{j, 4};
        info = struct('route', R.label, 'passes', lay.nPass, 'design', list{j, 1}, 'material', list{j, 2});
        [rec, r] = designRecord(p, list{j, 3}, up, q, info);
        rec.ch_per_pass = rec.N_ch/lay.nPass;
        rec.dPturn_kPa  = r.dPturn/1e3;
        rec.hot_device  = r.iHot;
        rec.hot_pass    = lay.pass(r.iHot);
        rec.hot_station = lay.station(r.iHot);
        rec.Tj_continued_C = NaN;  rec.dTj_continued_K = NaN;
        if lay.nPass > 1
            b = designRecord(continuedDevelopment(p), list{j, 3}, up, q, info);
            rec.Tj_continued_C  = b.Tj_C;
            rec.dTj_continued_K = b.Tj_C - rec.Tj_C;
        end
        cells{end+1} = rec;                                                         %#ok<AGROW>
    end
end
T = struct2table([cells{:}]');
end

function list = routeDesignList(R, S)
% Key designs of one route, shared by routeTable and the pump step (Sec. 8): {label, material, design
% (N, w, H, tb), plate k}. The baseline channels and, with the optimizer, each material's nominal
% margin pick and best designs within 5 kPa and within the dP cap.
p0 = R.p0;  mats = S.opt.materials;
list = {baseLabel(), mats.name(mats.k == p0.kcp), struct('N', p0.Nch, 'w', p0.w, 'H', p0.H, 'tb', p0.tb), p0.kcp};
if ~S.opt.enable, return; end
P = R.O.picks(R.O.picks.variant == R.O.variants(1), :);
for m = 1:height(mats)
    for lbl = [R.O.marginLabel, "best, dP <= 5 kPa", sprintf("max margin, dP <= %g kPa", S.opt.dPmax/1e3)]
        k = find(P.material == mats.name(m) & P.pick == lbl, 1);
        if isempty(k), continue; end
        d = struct('N', P.N_ch(k), 'w', P.w_mm(k)*1e-3, 'H', P.H_mm(k)*1e-3, 'tb', P.tb_mm(k)*1e-3);
        list(end+1, :) = {mats.short(m) + ": " + lbl, mats.name(m), d, mats.k(m)};   %#ok<AGROW>
    end
end
end

function printRoutes(Rc, RT, bestLabel, ops, S)
% Side-by-side summary of the coolant routes (change C7) from the route table.
fprintf('\n=== Coolant routes (TSC, per-device clamping, best admissible TIM, %s load) ===\n', ops.short(S.opt.iOp));
for io = 1:numel(Rc)
    r = Rc{io};  lay = r.p0.layout;
    t = RT(RT.route == r.label, :);
    b = t(t.design == baseLabel(), :);
    perPass = "";  if lay.nPass > 1, perPass = sprintf(', %d per pass', b.ch_per_pass); end
    if lay.nPass > 1
        hot = sprintf('pass %d, device %d of %d', b.hot_pass, b.hot_station, lay.nRows);
    else
        hot = sprintf('row %d, column %d', lay.row(b.hot_device), lay.col(b.hot_device));
    end
    fprintf('  %-34s plate %2.0f x %2.0f mm, %2d channels%s: Re %4.0f, dP %5.2f kPa, R_eff %.3f K/W, T_j %.1f C (hottest: %s)\n', ...
        r.label, r.p0.Wcp*1e3, r.p0.L*1e3, b.N_ch, perPass, b.Re, b.dP_kPa, b.Reff, b.Tj_C, hot);
    if lay.nPass > 1
        fprintf('      development continued through the turns (bound): baseline T_j %+.1f K\n', b.dTj_continued_K);
    end
    if ~S.opt.enable, continue; end
    for m = 1:height(S.opt.materials)
        s = S.opt.materials.short(m);
        a = t(t.design == s + ": " + r.O.marginLabel, :);
        c = t(t.design == s + ": best, dP <= 5 kPa", :);
        e = t(t.design == s + ": " + sprintf("max margin, dP <= %g kPa", S.opt.dPmax/1e3), :);
        dPm = NaN;  if ~isempty(a), dPm = a.dP_kPa(1); end
        Tj5 = NaN;  if ~isempty(c), Tj5 = c.Tj_C(1); end
        TjX = NaN;  dPX = NaN;  if ~isempty(e), TjX = e.Tj_C(1);  dPX = e.dP_kPa(1); end
        fprintf('      optimized %-10s %s at %.2f kPa; best within 5 kPa: T_j %.1f C; best within %g kPa: T_j %.1f C at %.1f kPa\n', ...
            S.opt.materials.name(m), r.O.marginLabel, dPm, Tj5, S.opt.dPmax/1e3, TjX, dPX);
        if lay.nPass > 1
            fprintf('      %-10s bound: margin pick %+.1f K, best within 5 kPa %+.1f K, best within %g kPa %+.1f K\n', ...
                S.opt.materials.short(m), fieldOr(a, 'dTj_continued_K'), fieldOr(c, 'dTj_continued_K'), ...
                S.opt.dPmax/1e3, fieldOr(e, 'dTj_continued_K'));
        end
    end
end
fprintf('  Figures 1-10 use: %s. Figure 11: the straight passes. Figures 12-14: all routes.\n', bestLabel);
end

function v = fieldOr(t, f)
% First value of column f of table t, or NaN for an empty table.
if isempty(t), v = NaN; else, v = t.(f)(1); end
end

function T = deviceTemperatures(p0, cfgs, rows, ops)
% Every device of the cluster for each configuration with its best admissible TIM, baseline channels.
recs = struct([]);
lay = p0.layout;
for i = 1:height(cfgs)
    p = applyArch(p0, cfgs.arch(i), cfgs.board(i));
    k = bestAdmissibleRow(rows, cfgs.compliantOnly(i));
    p.RppTIM = rows.Rpp(k);
    r = coldPlateModel(p);
    for d = 1:p.Ndev
        Rdev = r.Rjc + r.Rpcb + r.Rtim + r.devRrest(d);
        n = numel(recs) + 1;
        recs(n).config    = cfgs.short(i);
        recs(n).TIM       = rows.short(k);
        recs(n).device    = d;
        recs(n).row       = lay.row(d);
        recs(n).column    = lay.col(d);
        recs(n).pass      = lay.pass(d);           % coolant pass (1 for a straight route)
        recs(n).station   = lay.station(d);        % order along the pass's flow
        recs(n).x_mm      = lay.x(d)*1e3;
        recs(n).y_mm      = lay.y(d)*1e3;
        recs(n).Rsp       = r.devTheta(d) - r.R1D - r.Rconv;
        recs(n).Rcal      = r.devRcal(d);
        recs(n).Reff      = Rdev;
        recs(n).Tj_1200_C = p.Tin + ops.qDev(1)*Rdev;
        recs(n).Tj_200_C  = p.Tin + ops.qDev(2)*Rdev;
        recs(n).hottest   = r.devRrest(d) >= max(r.devRrest)*(1 - 1e-9);   % mirror-image ties are all marked
    end
end
T = struct2table(recs);
end

function T = stackRoutes(Rc, getter)
% One table from every coolant route, stacked, with the route in the first column.
parts = cell(numel(Rc), 1);
for io = 1:numel(Rc)
    t = getter(Rc{io});
    parts{io} = addvars(t, repmat(Rc{io}.label, height(t), 1), 'Before', 1, 'NewVariableNames', 'route');
end
T = vertcat(parts{:});
end

function G = runGeometrySweep(S, p)
% Geometry-only quantities over N_ch x D_h for one architecture. Arrays are
% [N_ch, D_h]; NaN = infeasible. R_TIM, R_jc and R_PCB are added later (series).
nN = numel(S.Nch);  nD = numel(S.Dh);
F = ["Rrest","R1D","Rsp","Rconv","Rcal","Re","regimeCode","Gz","u","S","hN","heff","etaF", ...
     "fD","dPfric","dPent","dPminor","dP","VdP","Ppump","w","tw","P","epsCh"];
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
            recs(n).hotDevice   = r.iHot;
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
            iN = iNb;  iD = iDb;  label = "baseline (2 x 5 mm channels)";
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
fprintf('\n=== Architecture cases, baseline channels (%d x 2 x 5 mm), %s, hottest device ===\n', ...
    p0.Nch, p0.layout.label);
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
    'YLim', [S.Nch(1) S.Nch(end)], 'YTick', 10:10:70);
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
subtitle(ax, {sprintf('2 x 3 cluster, %s, plate %.0f x %.0f mm, baseline channels (%d x 2 x 5 mm); hottest device.', ...
    p0.layout.label, p0.Wcp*1e3, p0.L*1e3, p0.Nch), sprintf(['Bar totals are R_{eff} [K/W]; T_j = %g \\circC + q R_{eff}. ', ...
    'R_{sp} includes heating by the neighboring devices. IMS dielectric values are assumed.'], p0.Tin)}, 'Color', C.ink2);
end

function fig = plotArchitectureBreakdownReport(Cases, rows, ops, p0, C)
% Report copy of Figure 1: the same bars, limits and legend under a short title, without the subtitle
% (its content moves to the caption, report_plan.tex).
fig = plotArchitectureBreakdown(Cases, rows, ops, p0, C);
ax = findobj(fig, 'Type', 'axes');
title(ax, 'Full-stack thermal resistance by cooling architecture', 'Color', C.ink1);
subtitle(ax, '');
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
subtitle(ax, sprintf(['Hottest device of the 2 x 3 cluster (%s), baseline channels; T_{in} = %g \\circC; ', ...
    'q does not depend on T_j (no R_{DS(on)} feedback).'], p0.layout.label, p0.Tin), 'Color', C.ink2);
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
subtitle(ax, {sprintf('2 x 3 cluster, %s, plate %.0f x %.0f mm; hottest device.', p0.layout.label, ...
    p0.Wcp*1e3, p0.L*1e3), sprintf('Black: %.1f W per device. Dotted: \\DeltaP. Dash-dot: flow regime. Grey: not shown.', ...
    ops.qDev(1))}, 'Color', C.ink2);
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


%% ===========================================================================
%  Optimization (Sec. 7)
%  ===========================================================================

function O = runOptimization(S, p0, cfgs, rows, ops, GT, BestG)
% Design optimization at one operating point:
%  1. Exhaustive search over (N_ch, w, H) per architecture x plate material.
%     Each geometry gets its exact optimal base thickness, because t_b only
%     changes R_1D + R_sp (not h_eff or dP).
%  2. Pareto fronts in (dP, T_j). A validity front drops laminar designs with
%     Gz < GzMin (outside the Leveque range).
%  3. Picks: best per dP budget, the margin pick, and the max margin. They are
%     refined with fmincon (or fminsearch) at N*-1 .. N*+1.
%  4. Best achievable design per configuration and material.
%  5. System curves (dP and T_j vs. flow) for the showcase designs.
lim  = S.opt.lim;
mats = S.opt.materials;
q    = ops.qDev(S.opt.iOp);
p0.twMin = lim.twMin;
O.q = q;  O.op = ops.short(S.opt.iOp);  O.lim = lim;  O.mats = mats;
O.useFmincon   = S.opt.useFmincon;
O.variants     = ["nominal", "Gz >= " + S.opt.GzMin];
O.todayVariant = "sweep (H 5 mm, t_b 3 mm, Al)";
O.marginLabel  = sprintf("%g K margin pick", S.opt.marginK);
O.Rtarget      = (p0.Tjmax - S.opt.marginK - p0.Tin)/q;      % R_eff that gives T_j = T_j,max - margin
O.label        = p0.layout.label;
fprintf('\n=== Optimization checks (%s) ===\n', O.label);

% 0) The search/front/pick code, restricted to the geometry sweep, must reproduce BestG
checkRestrictedOptimizer(S, p0, rows, BestG);

% 1) Exhaustive search per architecture x material
archs = ["TSC", "BSC"];
O.D = cell(numel(archs), height(mats));
for a = 1:numel(archs)
    for m = 1:height(mats)
        p = applyArch(p0, archs(a), "none");     % the cold-plate part does not depend on the board
        p.kcp = mats.k(m);
        O.D{a, m} = designSearch(p, S.opt.grid.N, S.opt.grid.w, S.opt.grid.H, lim, lim.tb, S.opt.dPmax);
    end
end
fprintf('  search: %d grid combinations; designs inside the limits and the dP cap per material: TSC %d, BSC %d\n', ...
    numel(S.opt.grid.N)*numel(S.opt.grid.w)*numel(S.opt.grid.H), numel(O.D{1, 1}.N), numel(O.D{2, 1}.N));

% 2) Fronts for the primary configuration (TSC, per-device clamping, best admissible TIM)
iP = find(cfgs.short == "TSC clamped");
[up, kB] = upstreamResistance(p0, cfgs, rows, iP);
O.up = up;  O.Rup = up.Rjc + up.Rpcb + up.Rtim;  O.tim = rows.short(kB);
O.front = cell(height(mats), 2);
for m = 1:height(mats)
    D = O.D{1, m};
    for v = 1:2
        mask = true(size(D.dP));
        if v == 2, mask = ~(D.regimeCode == 1 & D.Gz < S.opt.GzMin); end
        f = paretoIndices(D.dP, D.Rrest, S.opt.dPmax, mask);
        if ~(all(diff(D.dP(f)) >= 0) && all(diff(D.Rrest(f)) < 0))
            error('coldPlateStudy:optimizer', 'Front %s / %s is not monotone.', mats.name(m), O.variants(v));
        end
        O.front{m, v} = f;
    end
end
iT = paretoIndices(GT.dP(:), GT.Rrest(:), S.opt.dPmax, GT.feasible(:));
[iN, iD] = ind2sub(size(GT.Rrest), iT);
O.today = struct('N', S.Nch(iN)', 'Dh', S.Dh(iD)', 'dP', GT.dP(iT), 'Rrest', GT.Rrest(iT), ...
    'Re', GT.Re(iT), 'Gz', GT.Gz(iT), 'regimeCode', GT.regimeCode(iT));

% 3) Picks, refinement and checks
cells = {};
for m = 1:height(mats)
    pT = applyArch(p0, "TSC", "none");  pT.kcp = mats.k(m);
    D = O.D{1, m};
    for v = 1:2
        P = frontPicks(D, O.front{m, v}, O.Rup, q, p0, S, O.marginLabel);
        for k = 1:numel(P)
            i = P(k).i;
            d = struct('N', D.N(i), 'w', D.w(i), 'H', D.H(i), 'tb', D.tb(i), 'Rrest', D.Rrest(i), 'dP', D.dP(i));
            refined = false;
            if v == 1                                    % refine the nominal picks only
                [d, refined] = refinePick(pT, d, P(k), O.Rup, O.Rtarget, lim, S.opt.useFmincon);
            end
            info = struct('material', mats.name(m), 'variant', O.variants(v), 'pick', P(k).label, 'refined', refined);
            rec = designRecord(pT, d, up, q, info);
            rec.active = activeConstraints(d, rec, lim, P(k), O.Rtarget, pT.Wcp);
            checkPick(pT, d, rec, P(k), lim, O.Rtarget, S, v);
            cells{end+1} = rec;                          %#ok<AGROW>
        end
    end
end
O.picks = struct2table([cells{:}]');
fprintf(['  PASS: %d picks re-evaluated by coldPlateModel, inside every limit and budget, ' ...
    'base thickness optimal (dense scan)\n'], height(O.picks));

% 4) Front table (optimized fronts and the v2-sweep front)
O.frontTable = frontTable(O, p0);

% 5) Best achievable design per configuration and material (grid search)
O.allConfigs = allConfigurations(O, S, p0, cfgs, rows, archs);

% 6) Showcase designs and their system curves
[O.showcase, O.sysCurves] = showcaseDesigns(O, S, p0, BestG, up);
end

function [up, kB] = upstreamResistance(p0, cfgs, rows, i)
% R_jc, R_PCB and the best admissible R_TIM of configuration i (series terms that do not depend on the channels).
p  = applyArch(p0, cfgs.arch(i), cfgs.board(i));
pc = pcbResistance(p.board, p.pcb);
kB = bestAdmissibleRow(rows, cfgs.compliantOnly(i));
up = struct('Rjc', p.Rjc, 'Rpcb', pc.R, 'Rtim', rows.Rpp(kB)/timArea(p));
end

function D = designSearch(p, Ns, ws, Hs, lim, tbSpec, dPmax)
% Evaluate every (N_ch, w, H) grid design that meets the limits and, if given, dP <= dPmax.
% tbSpec = [min max]: optimal base thickness per design; scalar: fixed base thickness.
if nargin < 7, dPmax = Inf; end
F = ["N","w","H","tb","Dh","tw","Rrest","R1D","Rsp","Rconv","Rcal","dP","VdP","Re","Gz","u","etaF","heff","regimeCode"];
nMax = numel(Ns)*numel(ws)*numel(Hs);
for f = F, D.(f) = NaN(nMax, 1); end
fixedTb = isscalar(tbSpec);
if fixedTb, p.tb = tbSpec; end
n = 0;
for N = Ns(:)'
    for w = ws(:)'
        if w < lim.wMin - 1e-12 || p.Wcp/N - w < lim.twMin - 1e-12, continue; end   % same wall test as channelGeometry
        for H = Hs(:)'
            if H < lim.Hmin - 1e-12 || H > lim.Hmax + 1e-12 || H/w > lim.ARmax*(1 + 1e-12), continue; end
            p.Nch = N;  p.w = w;  p.H = H;
            r = coldPlateModel(p);
            if ~r.feasible || r.dP > dPmax, continue; end     % dP does not depend on t_b
            if fixedTb
                tb = tbSpec;  Rrest = r.Rrest;  R1D = r.R1D;  Rsp = r.Rsp;  Rcal = r.Rcal;
            else
                [tb, Rrest, R1D, Rsp, Rcal] = optimalBase(p, r, tbSpec);
            end
            n = n + 1;
            D.N(n) = N;  D.w(n) = w;  D.H(n) = H;  D.tb(n) = tb;  D.Dh(n) = r.Dh;  D.tw(n) = r.tw;
            D.R1D(n) = R1D;  D.Rsp(n) = Rsp;  D.Rconv(n) = r.Rconv;  D.Rcal(n) = Rcal;
            D.Rrest(n) = Rrest;
            D.dP(n) = r.dP;  D.VdP(n) = r.VdP;  D.Re(n) = r.Re;  D.Gz(n) = r.Gz;  D.u(n) = r.u;
            D.etaF(n) = r.etaF;  D.heff(n) = r.heff;  D.regimeCode(n) = r.regimeCode;
        end
    end
end
for f = F, D.(f) = D.(f)(1:n); end
D.arch = p.arch;  D.kcp = p.kcp;
end

function [tb, Rrest, R1D, Rsp, Rcal] = optimalBase(p, r, tbRange)
% Base thickness that minimizes the hottest device's cold-plate resistance for this geometry
% (h_eff, dP and the coolant rise do not depend on t_b; the hottest device may change with t_b).
f  = @(t) max(mcyEval(p.mcy, t, p.kcp, r.heff) + r.devRcal);
tb = fminbnd(f, tbRange(1), tbRange(2), optimset('TolX', 1e-6));
theta = mcyEval(p.mcy, tb, p.kcp, r.heff);
[Rrest, i] = max(theta + r.devRcal);
R1D  = tb/(p.kcp*r.Ap);
Rsp  = theta(i) - R1D - r.Rconv;
Rcal = r.devRcal(i);
end

function idx = paretoIndices(dP, R, dPmax, mask)
% Non-dominated designs in (dP, R): sorted by dP, each with a lower R than every cheaper design.
cand = find(mask(:) & dP(:) <= dPmax);
[~, o] = sortrows([dP(cand), R(cand)]);
cand = cand(o);
keep = false(size(cand));  best = Inf;
for i = 1:numel(cand)
    if R(cand(i)) < best - 1e-12, keep(i) = true;  best = R(cand(i)); end
end
idx = cand(keep);
end

function P = frontPicks(D, idx, Rup, q, p0, S, marginLabel)
% Picks on one front: the best design within each dP budget, the lowest-dP
% design with the safety margin, and the best design within the dP cap.
P = struct('label', {}, 'kind', {}, 'budget', {}, 'i', {});
if isempty(idx), return; end
for b = S.dPbudgets
    k = find(D.dP(idx) <= b, 1, 'last');
    if ~isempty(k)
        P(end+1) = struct('label', sprintf("best, dP <= %g kPa", b/1e3), 'kind', "budget", 'budget', b, 'i', idx(k)); %#ok<AGROW>
    end
end
Tj = p0.Tin + q*(Rup + D.Rrest(idx));
k = find(Tj <= p0.Tjmax - S.opt.marginK, 1, 'first');
if ~isempty(k)
    P(end+1) = struct('label', marginLabel, 'kind', "margin", 'budget', NaN, 'i', idx(k));
end
P(end+1) = struct('label', sprintf("max margin, dP <= %g kPa", S.opt.dPmax/1e3), 'kind', "budget", ...
    'budget', S.opt.dPmax, 'i', idx(end));
end

function [d, refined] = refinePick(p, d0, pick, Rup, Rtarget, lim, useFmincon)
% Polish a grid pick in continuous (w, H) at N*-1, N*, N*+1. The base thickness
% stays optimal inside every evaluation. A result is kept only if it is
% feasible and better than the grid pick.
d = d0;  refined = false;
np = p.layout.nPass;                                 % channel counts stay multiples of the pass count (C7)
for N = d0.N + np*(-1:1)
    ubw = p.Wcp/N - lim.twMin;                       % widest channel that leaves the minimum wall
    if N < max(2, np) || ubw < lim.wMin, continue; end
    lb = [lim.wMin, lim.Hmin]*1e3;  ub = [ubw, lim.Hmax]*1e3;   % design vector x = [w H] in mm
    x0 = min(max([d0.w, d0.H]*1e3, lb), ub);
    ev = @(x) evalDesign(p, N, x(1)*1e-3, x(2)*1e-3, lim.tb);
    if pick.kind == "margin"                         % lowest dP that keeps T_j <= T_j,max - margin
        obj = @(x) fieldOf(ev(x), 'dP')/1e3;
        con = @(x) [x(2)/x(1) - lim.ARmax; (Rup + fieldOf(ev(x), 'Rrest'))/Rtarget - 1];
    else                                             % lowest R_eff within the dP budget
        obj = @(x) fieldOf(ev(x), 'Rrest');
        con = @(x) [x(2)/x(1) - lim.ARmax; fieldOf(ev(x), 'dP')/pick.budget - 1];
    end
    if useFmincon
        x = solveFmincon(obj, con, x0, lb, ub);
    else
        x = solveFminsearch(obj, con, x0, lb, ub);
    end
    x = pullBackToFeasible(x, x0, con);
    if any(con(x) > 1e-10), continue; end            % no feasible result at this N
    e = ev(x);
    if pick.kind == "margin", better = e.dP < d.dP; else, better = e.Rrest < d.Rrest; end
    if better
        d = struct('N', N, 'w', x(1)*1e-3, 'H', x(2)*1e-3, 'tb', e.tb, 'Rrest', e.Rrest, 'dP', e.dP);
        refined = true;
    end
end
end

function e = evalDesign(p, N, w, H, tbRange)
% Cold-plate resistance at the optimal base thickness, and dP, for one geometry.
p.Nch = N;  p.w = w;  p.H = H;
r = coldPlateModel(p);
if ~r.feasible
    e = struct('Rrest', 1e3, 'dP', 1e9, 'tb', NaN);
    return
end
[tb, Rrest] = optimalBase(p, r, tbRange);
e = struct('Rrest', Rrest, 'dP', r.dP, 'tb', tb);
end

function v = fieldOf(s, f)
v = s.(f);
end

function x = solveFmincon(obj, con, x0, lb, ub)
ws = warning('off', 'all');  restore = onCleanup(@() warning(ws));   %#ok<NASGU>
opts = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'off', 'MaxFunctionEvaluations', 3000, ...
    'MaxIterations', 400, 'StepTolerance', 1e-12, 'ConstraintTolerance', 1e-10, 'OptimalityTolerance', 1e-10);
x = fmincon(obj, x0, [], [], [], [], lb, ub, @(x) deal(con(x), []), opts);
end

function x = solveFminsearch(obj, con, x0, lb, ub)
% Base-MATLAB fallback: bounds through an arctan map, constraints through a steep penalty.
ws = warning('off', 'all');  restore = onCleanup(@() warning(ws));   %#ok<NASGU>
tr  = @(z) lb + (ub - lb).*(0.5 + atan(z)/pi);
itr = @(x) tan(pi*((x - lb)./(ub - lb) - 0.5));
f   = @(z) obj(tr(z)) + 1e6*sum(max(0, con(tr(z))).^2);
z0  = itr(min(max(x0, lb + 1e-6*(ub - lb)), ub - 1e-6*(ub - lb)));
z   = fminsearch(f, z0, optimset('TolX', 1e-10, 'TolFun', 1e-12, 'MaxFunEvals', 6000, 'MaxIter', 6000, 'Display', 'off'));
x   = tr(z);
end

function x = pullBackToFeasible(x, x0, con)
% If x violates a constraint and the start x0 is feasible, step back toward x0 until feasible.
if all(con(x) <= 0) || any(con(x0) > 0), return; end
lo = 0;  hi = 1;
for k = 1:50
    mid = (lo + hi)/2;
    if all(con(x0 + mid*(x - x0)) <= 0), lo = mid; else, hi = mid; end
end
x = x0 + lo*(x - x0);
end

function [rec, r] = designRecord(p, d, up, q, info)
% Full coldPlateModel evaluation of one design (d: N, w, H, tb) as a table row (r: the model output).
p.Nch = d.N;  p.w = d.w;  p.H = d.H;  p.tb = d.tb;
r = coldPlateModel(p);
if ~r.feasible, error('coldPlateStudy:optimizer', 'A selected design is infeasible.'); end
rec = info;
rec.N_ch = d.N;  rec.w_mm = d.w*1e3;  rec.H_mm = d.H*1e3;  rec.tb_mm = d.tb*1e3;
rec.Dh_mm = r.Dh*1e3;  rec.tw_mm = r.tw*1e3;  rec.depth_over_width = d.H/d.w;  rec.k_plate = p.kcp;
rec.Vdot_Lmin = p.Vdot*60000;  rec.Re = r.Re;  rec.regime = regimeName(r.regimeCode);  rec.Gz = r.Gz;
rec.u_m_s = r.u;  rec.eta_f = r.etaF;  rec.h_eff = r.heff;  rec.dP_kPa = r.dP/1e3;  rec.VdP_W = r.VdP;
rec.Rjc = up.Rjc;  rec.Rpcb = up.Rpcb;  rec.Rtim = up.Rtim;
rec.R1D = r.R1D;  rec.Rsp = r.Rsp;  rec.Rconv = r.Rconv;  rec.Rcal = r.Rcal;
rec.Reff = up.Rjc + up.Rpcb + up.Rtim + r.Rrest;
rec.Tj_C = p.Tin + q*rec.Reff;  rec.margin_K = p.Tjmax - rec.Tj_C;  rec.qmax_W = (p.Tjmax - p.Tin)/rec.Reff;
rec.flag_lowGz = r.flagLowGz;  rec.flag_highU = r.flagHighU;
end

function s = activeConstraints(d, rec, lim, pick, Rtarget, Wcp)
% Limits the design sits on (within 0.1 %).
a = strings(0);  rt = 1e-3;
if Wcp/d.N - d.w <= lim.twMin*(1 + rt), a(end+1) = "wall"; end
if d.w <= lim.wMin*(1 + rt), a(end+1) = "width"; end
if d.H >= lim.Hmax*(1 - rt), a(end+1) = "depth"; end
if d.H/d.w >= lim.ARmax*(1 - rt), a(end+1) = "depth/width"; end
if d.tb <= lim.tb(1)*(1 + rt) || d.tb >= lim.tb(2)*(1 - rt), a(end+1) = "base"; end
if pick.kind == "margin"
    if rec.Reff >= Rtarget*(1 - rt), a(end+1) = "T_j target"; end
elseif rec.dP_kPa*1e3 >= pick.budget*(1 - rt)
    a(end+1) = "dP";
end
if isempty(a), s = "-"; else, s = strjoin(a, ", "); end
end

function checkPick(p, d, rec, pick, lim, Rtarget, S, v)
% A pick must reproduce its search value, meet every limit and budget, and
% have the optimal base thickness.
ok = abs(rec.Reff - rec.Rjc - rec.Rpcb - rec.Rtim - d.Rrest) <= 1e-9*d.Rrest;
ok = ok && p.Wcp/d.N - d.w >= lim.twMin - 1e-12 && d.w >= lim.wMin - 1e-12 && d.H >= lim.Hmin - 1e-12 ...
        && d.H <= lim.Hmax + 1e-12 && d.H/d.w <= lim.ARmax*(1 + 1e-9) ...
        && d.tb >= lim.tb(1) - 1e-12 && d.tb <= lim.tb(2) + 1e-12;
if pick.kind == "margin"
    ok = ok && rec.Reff <= Rtarget*(1 + 1e-9);
else
    ok = ok && rec.dP_kPa*1e3 <= pick.budget*(1 + 1e-9);
end
if v == 2 && rec.regime == "laminar", ok = ok && rec.Gz >= S.opt.GzMin; end
p.Nch = d.N;  p.w = d.w;  p.H = d.H;  p.tb = d.tb;
r = coldPlateModel(p);
Rscan = arrayfun(@(t) max(mcyEval(p.mcy, t, p.kcp, r.heff) + r.devRcal), linspace(lim.tb(1), lim.tb(2), 2001));
ok = ok && r.Rrest <= min(Rscan) + 1e-7;
if ~ok
    error('coldPlateStudy:optimizer', 'Pick "%s" (%s, %s) failed its checks.', pick.label, rec.material, rec.variant);
end
end

function checkRestrictedOptimizer(S, p0, rows, BestG)
% The search, front and pick code, run on the geometry sweep (same grid, depth 5 mm,
% base 3 mm, Al, walls >= 0.5 mm only), must reproduce best_geometry for TSC clamped.
p = applyArch(p0, "TSC", "none");
lim = struct('twMin', p0.twMin, 'wMin', 0, 'Hmin', 0, 'Hmax', Inf, 'ARmax', Inf);
D = designSearch(p, S.Nch, widthFromDh(S.Dh, p0.H), p0.H, lim, p0.tb);
kB = bestAdmissibleRow(rows, false);
Rup = p.Rjc + rows.Rpp(kB)/timArea(p);
idx = paretoIndices(D.dP, D.Rrest, Inf, true(size(D.dP)));
ref = BestG(BestG.config == "TSC clamped" & startsWith(BestG.design, "best"), :);
ok = height(ref) > 0;
for k = 1:height(ref)
    b = sscanf(char(ref.design(k)), 'best, dP <= %f kPa')*1e3;
    j = idx(find(D.dP(idx) <= b, 1, 'last'));
    ok = ok && abs(Rup + D.Rrest(j) - ref.Reff(k)) <= 1e-9*ref.Reff(k) && D.N(j) == ref.N_ch(k) ...
            && abs(D.Dh(j)*1e3 - ref.Dh_mm(k)) <= 1e-9*ref.Dh_mm(k);
end
if ~ok
    error('coldPlateStudy:optimizer', 'The restricted optimizer does not reproduce best_geometry (TSC clamped).');
end
fprintf('  PASS: restricted optimizer reproduces the best-geometry table (%d budgets)\n', height(ref));
end

function T = frontTable(O, p0)
% Every front point: optimized Al/Cu (nominal and validity) and the v2-sweep front.
vars = {'material', 'variant', 'N_ch', 'w_mm', 'H_mm', 'tb_mm', 'Dh_mm', 'depth_over_width', 'Re', ...
        'regime', 'Gz', 'dP_kPa', 'VdP_W', 'Reff', 'Tj_C'};
cells = {};
for m = 1:height(O.mats)
    D = O.D{1, m};
    for v = 1:2
        f = O.front{m, v};  n = numel(f);
        cells{end+1} = table(repmat(O.mats.name(m), n, 1), repmat(O.variants(v), n, 1), D.N(f), D.w(f)*1e3, ...
            D.H(f)*1e3, D.tb(f)*1e3, D.Dh(f)*1e3, D.H(f)./D.w(f), D.Re(f), regimeName(D.regimeCode(f)), D.Gz(f), ...
            D.dP(f)/1e3, D.VdP(f), O.Rup + D.Rrest(f), p0.Tin + O.q*(O.Rup + D.Rrest(f)), 'VariableNames', vars); %#ok<AGROW>
    end
end
t = O.today;  n = numel(t.N);  w = widthFromDh(t.Dh, p0.H);
cells{end+1} = table(repmat(O.mats.name(1), n, 1), repmat(O.todayVariant, n, 1), t.N, w*1e3, ...
    repmat(p0.H*1e3, n, 1), repmat(p0.tb*1e3, n, 1), t.Dh*1e3, p0.H./w, t.Re, regimeName(t.regimeCode), t.Gz, ...
    t.dP/1e3, p0.Vdot*t.dP, O.Rup + t.Rrest, p0.Tin + O.q*(O.Rup + t.Rrest), 'VariableNames', vars);
T = vertcat(cells{:});
end

function T = allConfigurations(O, S, p0, cfgs, rows, archs)
% Best achievable design (grid search, dP <= cap) for every configuration and plate material.
cells = {};
Rlim = (p0.Tjmax - p0.Tin)/O.q;
for i = 1:height(cfgs)
    [up, kB] = upstreamResistance(p0, cfgs, rows, i);
    Rup = up.Rjc + up.Rpcb + up.Rtim;
    a = find(archs == cfgs.arch(i));
    for m = 1:height(O.mats)
        D = O.D{a, m};
        Rr = D.Rrest;  Rr(D.dP > S.opt.dPmax) = Inf;
        [~, j] = min(Rr);
        p = applyArch(p0, cfgs.arch(i), cfgs.board(i));  p.kcp = O.mats.k(m);
        d = struct('N', D.N(j), 'w', D.w(j), 'H', D.H(j), 'tb', D.tb(j));
        info = struct('config', cfgs.short(i), 'TIM', rows.short(kB), 'material', O.mats.name(m));
        rec = designRecord(p, d, up, O.q, info);
        rec.meets_Tjmax = rec.Tj_C <= p0.Tjmax;
        ok = D.dP <= S.opt.dPmax & Rup + D.Rrest <= Rlim;
        if any(ok), rec.min_dP_to_meet_kPa = min(D.dP(ok))/1e3; else, rec.min_dP_to_meet_kPa = NaN; end
        cells{end+1} = rec;                                                         %#ok<AGROW>
    end
end
T = struct2table([cells{:}]');
end

function [T, Curves] = showcaseDesigns(O, S, p0, BestG, up)
% The designs carried forward: the baseline, the v2-sweep best at 5 kPa, and
% the optimized Al/Cu margin picks and 5 kPa picks. Each is evaluated at
% 10 L/min, plus system curves over S.opt.VdotCurve.
b5 = BestG(BestG.config == "TSC clamped" & BestG.design == "best, dP <= 5 kPa", :);
list = {baseLabel(), 1, struct('N', p0.Nch, 'w', p0.w, 'H', p0.H, 'tb', p0.tb)};
if ~isempty(b5)                % a serpentine's sweep space may have no design within 5 kPa
    list(end+1, :) = {"sweep, best <= 5 kPa", 1, struct('N', b5.N_ch, 'w', b5.w_mm*1e-3, 'H', p0.H, 'tb', p0.tb)};
end
for m = 1:height(O.mats)
    for lbl = [O.marginLabel, "best, dP <= 5 kPa"]
        r = O.picks(O.picks.material == O.mats.name(m) & O.picks.variant == O.variants(1) & O.picks.pick == lbl, :);
        if isempty(r), continue; end
        if lbl == O.marginLabel, nm = O.mats.short(m) + ": " + lbl; else, nm = O.mats.short(m) + ": best <= 5 kPa"; end
        list(end+1, :) = {nm, m, struct('N', r.N_ch, 'w', r.w_mm*1e-3, 'H', r.H_mm*1e-3, 'tb', r.tb_mm*1e-3)}; %#ok<AGROW>
    end
end
recs = {};  crv = {};
for k = 1:size(list, 1)
    m = list{k, 2};
    p = applyArch(p0, "TSC", "none");  p.kcp = O.mats.k(m);
    info = struct('design', list{k, 1}, 'material', O.mats.name(m), 'mat', O.mats.short(m));
    recs{end+1} = designRecord(p, list{k, 3}, up, O.q, info);                     %#ok<AGROW>
    for V = S.opt.VdotCurve
        p.Vdot = V;
        crv{end+1} = designRecord(p, list{k, 3}, up, O.q, info);                  %#ok<AGROW>
    end
end
T = struct2table([recs{:}]');
Curves = struct2table([crv{:}]');
end

function s = baseLabel()
% Name of the baseline design in the showcase tables and figures.
s = "Baseline";
end

function printOptimization(O, S, p0)
L = O.lim;
if O.useFmincon, solver = "fmincon (sqp)"; else, solver = "fminsearch (penalty)"; end
fprintf('\n=== Optimization at the %s load (%.2f W per device): TSC, per-device clamping, %s, %s ===\n', ...
    O.op, O.q, O.tim, O.label);
fprintf('  Fixed: %g L/min, T_in = %g C; R_jc + R_TIM = %.3f K/W. Margin pick: T_j <= %g C. Refinement: %s.\n', ...
    p0.Vdot*60000, p0.Tin, O.Rup, p0.Tjmax - S.opt.marginK, solver);
fprintf('  Limits [A]: walls >= %.2g mm, width >= %.2g mm, depth %.3g-%.3g mm, depth/width <= %g, base %.3g-%.3g mm\n', ...
    L.twMin*1e3, L.wMin*1e3, L.Hmin*1e3, L.Hmax*1e3, L.ARmax, L.tb(1)*1e3, L.tb(2)*1e3);
fprintf('  %-10s %-9s %-24s %4s %6s %5s %5s %5s %7s %6s %8s %5s %5s  %-26s %s\n', 'material', 'variant', 'pick', ...
    'N', 'w mm', 'H mm', 'tb mm', 'H/w', 'dP kPa', 'T_j C', 'margin K', 'Re', 'Gz', 'active limits', 'refined');
P = O.picks;
for i = 1:height(P)
    fprintf('  %-10s %-9s %-24s %4d %6.2f %5.2f %5.2f %5.1f %7.2f %6.1f %8.1f %5.0f %5.0f  %-26s %s\n', P.material(i), ...
        P.variant(i), P.pick(i), P.N_ch(i), P.w_mm(i), P.H_mm(i), P.tb_mm(i), P.depth_over_width(i), P.dP_kPa(i), ...
        P.Tj_C(i), P.margin_K(i), P.Re(i), P.Gz(i), P.active(i), string(P.refined(i)));
end
fprintf('\n=== Best achievable per configuration (grid search, dP <= %g kPa) at the %s load, %s ===\n', ...
    S.opt.dPmax/1e3, O.op, O.label);
A = O.allConfigs;
fprintf('  %-16s %-21s %-10s %7s %8s %8s  %s\n', 'configuration', 'TIM', 'material', 'R_eff', 'q_max W', 'T_j C', ...
    'meets T_j,max');
for i = 1:height(A)
    fprintf('  %-16s %-21s %-10s %7.3f %8.1f %8.1f  %s\n', A.config(i), A.TIM(i), A.material(i), A.Reff(i), ...
        A.qmax_W(i), A.Tj_C(i), yesNo(A.meets_Tjmax(i)));
end
end

function s = yesNo(tf)
if tf, s = "yes"; else, s = "no"; end
end

function fig = plotParetoFronts(O, S, p0, C)
% Figure 7: lowest T_j vs. dP at the optimization load: geometry sweep vs. optimized Al and Cu.
F = O.frontTable;
fig = figure('Color', C.surface, 'Position', [60 60 1150 660]);
ax = axes(fig);  styleAxes(ax, C);  hold(ax, 'on');
ax.YGrid = 'on';  ax.XGrid = 'on';  ax.XMinorGrid = 'off';  ax.XMinorTick = 'off';
h = gobjects(0);  lab = strings(0);
t = F(F.variant == O.todayVariant, :);
h(end+1) = plot(ax, t.dP_kPa, t.Tj_C, '-', 'Color', C.ink2, 'LineWidth', 2);
lab(end+1) = "sweep space: depth 5 mm, base 3 mm, Al";
for m = 1:height(O.mats)
    for v = 1:2
        t = F(F.material == O.mats.name(m) & F.variant == O.variants(v), :);
        if v == 1
            ls = '-';   nm = "optimized, " + O.mats.name(m);
        else
            ls = '--';  nm = "optimized, " + O.mats.name(m) + ", Leveque-valid designs only (Gz \geq " + S.opt.GzMin + ")";
        end
        h(end+1) = plot(ax, t.dP_kPa, t.Tj_C, ls, 'Color', C.cat(m, :), 'LineWidth', 2);   %#ok<AGROW>
        lab(end+1) = nm;                                                                 %#ok<AGROW>
    end
end
yline(ax, p0.Tjmax, '--', sprintf('T_{j,max} = %g \\circC', p0.Tjmax), 'Color', C.ink1, 'LineWidth', 1, ...
    'LabelHorizontalAlignment', 'right', 'FontSize', 9);
yline(ax, p0.Tin + O.Rtarget*O.q, ':', sprintf('%g K margin', S.opt.marginK), 'Color', C.ink1, 'LineWidth', 1, ...
    'LabelHorizontalAlignment', 'right', 'FontSize', 9);
for m = 1:height(O.mats)
    P = O.picks(O.picks.material == O.mats.name(m) & O.picks.variant == O.variants(1), :);
    col = C.cat(m, :);
    plot(ax, P.dP_kPa, P.Tj_C, 'o', 'MarkerSize', 7, 'MarkerFaceColor', col, 'MarkerEdgeColor', C.surface, 'LineWidth', 1.5);
    k = find(P.pick == O.marginLabel, 1);
    if ~isempty(k)
        xk = P.dP_kPa(k);  yk = P.Tj_C(k);
        xt = xk*1.7;  yt = yk - 1.5 - 4.5*(m == 1);  % label in the empty band below the fronts, with a leader line
        plot(ax, [xk, xt], [yk, yt + 0.3], '-', 'Color', C.ink2, 'LineWidth', 0.75);
        plot(ax, xk, yk, 'd', 'MarkerSize', 10, 'MarkerFaceColor', col, 'MarkerEdgeColor', C.ink1, 'LineWidth', 1);
        text(ax, xt, yt, sprintf('%s margin pick: %.2f kPa\n%d channels, %.2f x %.1f mm, base %.1f mm', ...
            O.mats.short(m), xk, P.N_ch(k), P.w_mm(k), P.H_mm(k), P.tb_mm(k)), 'Color', C.ink1, 'FontSize', 8, ...
            'VerticalAlignment', 'top', 'BackgroundColor', C.surface, 'Margin', 1);
    end
end
b = O.showcase(O.showcase.design == baseLabel(), :);
plot(ax, b.dP_kPa, b.Tj_C, 'o', 'MarkerSize', 9, 'MarkerFaceColor', C.ink1, 'MarkerEdgeColor', C.surface, 'LineWidth', 1.5);
text(ax, b.dP_kPa*1.12, b.Tj_C + 0.8, 'baseline', 'Color', C.ink1, 'FontSize', 9);
set(ax, 'XScale', 'log', 'XLim', [0.1 S.opt.dPmax/1e3], 'XTick', [0.1 0.2 0.5 1 2 5 10 20 50], ...
    'YLim', [5*floor(min(F.Tj_C)/5) - 5, 195]);
ax.XAxis.TickLabelFormat = '%g';
xlabel(ax, sprintf('Cold plate pressure drop at %g L/min  [kPa]   (ideal pumping power = %.3f W per kPa)', ...
    p0.Vdot*60000, p0.Vdot*1e3), 'Color', C.ink2);
ylabel(ax, sprintf('T_j at %.1f W per device (%s)  [\\circC]', O.q, O.op), 'Color', C.ink2);
lg = legend(h, lab, 'Location', 'northeast', 'Box', 'off');  lg.TextColor = C.ink2;  lg.FontSize = 9;
title(ax, sprintf('Optimized cold plates at the %s load: TSC, per-device clamping, %s', O.op, O.tim), 'Color', C.ink1);
L = O.lim;
subtitle(ax, {sprintf(['Lowest T_j of the hottest device at each pressure drop (2 x 3 cluster, %s). ', ...
    'Free: channel count, width, depth and base thickness.'], O.label), ...
    sprintf('Limits [A]: walls \\geq %.1f mm, widths \\geq %.1f mm, depth \\leq %g mm, depth/width \\leq %g, base %g-%g mm.', ...
    L.twMin*1e3, L.wMin*1e3, L.Hmax*1e3, L.ARmax, L.tb(1)*1e3, L.tb(2)*1e3), ...
    'Dots: best design within 2, 5, 10, 20 and 50 kPa. Diamonds: lowest-\DeltaP design that keeps the margin.'}, ...
    'Color', C.ink2);
end

function fig = plotParetoFrontsReport(O, S, p0, C)
% Report copy of Figure 7: the optimized Al and Cu fronts with the baseline and the chosen design
% (S.final.design) only. No sweep space, Leveque-valid variant, margin line or picks; the limits and
% the load move to the caption (report_plan.tex).
F = O.frontTable;
fig = figure('Color', C.surface, 'Position', [60 60 1150 660]);
ax = axes(fig);  styleAxes(ax, C);  hold(ax, 'on');
ax.YGrid = 'on';  ax.XGrid = 'on';  ax.XMinorGrid = 'off';  ax.XMinorTick = 'off';
ax.Layer = 'bottom';                                    % grid under the labels, so their backgrounds mask it
h = gobjects(0);  lab = strings(0);
for m = 1:height(O.mats)
    t = F(F.material == O.mats.name(m) & F.variant == O.variants(1), :);
    h(end+1) = plot(ax, t.dP_kPa, t.Tj_C, '-', 'Color', C.cat(m, :), 'LineWidth', 2);   %#ok<AGROW>
    lab(end+1) = O.mats.name(m);                                                          %#ok<AGROW>
end
yline(ax, p0.Tjmax, '--', sprintf('T_{j,max} = %g \\circC', p0.Tjmax), 'Color', C.ink1, 'LineWidth', 1, ...
    'LabelHorizontalAlignment', 'right', 'FontSize', 9);
b = O.showcase(O.showcase.design == baseLabel(), :);
plot(ax, b.dP_kPa, b.Tj_C, 'o', 'MarkerSize', 9, 'MarkerFaceColor', C.ink1, 'MarkerEdgeColor', C.surface, 'LineWidth', 1.5);
text(ax, b.dP_kPa*1.12, b.Tj_C + 0.8, 'baseline', 'Color', C.ink1, 'FontSize', 9, ...
    'BackgroundColor', C.surface, 'Margin', 1);
d = split(S.final.design, ": ");                       % e.g. "Cu" and "best, dP <= 5 kPa"
m = find(O.mats.short == d(1), 1);
if O.label == S.final.route && ~isempty(m)
    P = O.picks(O.picks.material == O.mats.name(m) & O.picks.variant == O.variants(1) & O.picks.pick == d(2), :);
    if ~isempty(P)
        P = P(1, :);
        plot(ax, P.dP_kPa, P.Tj_C, 'd', 'MarkerSize', 11, 'MarkerFaceColor', C.cat(m, :), ...
            'MarkerEdgeColor', C.ink1, 'LineWidth', 1);
        text(ax, P.dP_kPa*1.18, P.Tj_C, sprintf('chosen %s design: %d channels, %.1f x %.1f mm', d(1), ...
            P.N_ch, P.w_mm, P.H_mm), 'Color', C.ink1, 'FontSize', 9, 'VerticalAlignment', 'middle', ...
            'BackgroundColor', C.surface, 'Margin', 1);
    end
end
set(ax, 'XScale', 'log', 'XLim', [0.1 S.opt.dPmax/1e3], 'XTick', [0.1 0.2 0.5 1 2 5 10 20 50], ...
    'YLim', [5*floor(min(F.Tj_C)/5) - 5, 195]);
ax.XAxis.TickLabelFormat = '%g';
xlabel(ax, sprintf('Cold plate pressure drop at %g L/min  [kPa]', p0.Vdot*60000), 'Color', C.ink2);
ylabel(ax, 'Junction temperature  [\circC]', 'Color', C.ink2);
lg = legend(h, lab, 'Location', 'northeast', 'Box', 'off');  lg.TextColor = C.ink2;  lg.FontSize = 9;
title(ax, 'Optimized cold plates: aluminum vs. copper', 'Color', C.ink1);
end

function fig = plotFrontVariables(O, C)
% Figure 8: how the optimal design changes along the (nominal) fronts.
F = O.frontTable;
vars  = {'N_ch', 'w_mm', 'H_mm', 'depth_over_width', 'tb_mm', 'Re'};
names = ["Number of channels N_{ch}", "Channel width w  [mm]", "Channel depth H  [mm]", "Depth / width", ...
         "Base thickness t_b  [mm]", "Reynolds number"];
L = O.lim;
fig = figure('Color', C.surface, 'Position', [60 60 1250 720]);
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
h = gobjects(height(O.mats), 1);
for k = 1:numel(vars)
    ax = nexttile(tl);  styleAxes(ax, C);  hold(ax, 'on');  ax.YGrid = 'on';  ax.XMinorTick = 'off';
    for m = 1:height(O.mats)
        t = F(F.material == O.mats.name(m) & F.variant == O.variants(1) & F.dP_kPa >= 0.1, :);
        h(m) = plot(ax, t.dP_kPa, t.(vars{k}), '-o', 'Color', C.cat(m, :), 'LineWidth', 1.25, 'MarkerSize', 3, ...
            'MarkerFaceColor', C.cat(m, :), 'MarkerEdgeColor', C.cat(m, :));
    end
    switch vars{k}
        case 'w_mm',             yline(ax, L.wMin*1e3, '--', 'min width', 'Color', C.ink2, 'FontSize', 8);
        case 'H_mm',             yline(ax, L.Hmax*1e3, '--', 'max depth', 'Color', C.ink2, 'FontSize', 8);
        case 'depth_over_width', yline(ax, L.ARmax, '--', 'max depth/width', 'Color', C.ink2, 'FontSize', 8);
        case 'tb_mm',            yline(ax, L.tb*1e3, '--', {'min base', 'max base'}, 'Color', C.ink2, 'FontSize', 8);
        case 'Re',               yline(ax, [2300 4000], ':', {'Re 2300', 'Re 4000'}, 'Color', C.ink2, 'FontSize', 8);
    end
    set(ax, 'XScale', 'log', 'XLim', [0.1 50], 'XTick', [0.1 0.5 2 10 50]);
    ax.XAxis.TickLabelFormat = '%g';
    ylabel(ax, names(k), 'Color', C.ink2);
end
lg = legend(h, "optimized, " + O.mats.name, 'Orientation', 'horizontal', 'Box', 'off');
lg.Layout.Tile = 'north';  lg.TextColor = C.ink2;
xlabel(tl, 'Cold plate pressure drop at 10 L/min  [kPa]', 'Color', C.ink2);
title(tl, sprintf('Optimal design variables along the Pareto front (%s load, TSC, per-device clamping)', O.op), ...
    'Color', C.ink1, 'FontWeight', 'bold');
end

function fig = plotOptimizedBreakdown(O, p0, C)
% Figure 9: resistance breakdown of the showcase designs at 10 L/min.
T = O.showcase;
layers = {'Rjc', 'Rtim', 'R1D', 'Rsp', 'Rconv', 'Rcal'};
slots  = [1 3 4 5 6 7];                     % same layer colors as Figure 1 (slot 2 = R_PCB, zero for TSC)
names  = ["R_{jc} package", "R_{TIM}", "R_{1D} base", "R_{sp} spreading", "R_{conv} channels", "R_{cal} coolant rise"];
Y = T{:, layers};  tot = sum(Y, 2);  x = (1:height(T))';
fig = figure('Color', C.surface, 'Position', [60 60 1300 680]);
ax = axes(fig);  styleAxes(ax, C);  hold(ax, 'on');  ax.YGrid = 'on';
b = bar(ax, x, Y, 0.45, 'stacked', 'EdgeColor', C.surface, 'LineWidth', 1);
for j = 1:numel(layers), b(j).FaceColor = C.cat(slots(j), :); end
xl = [0.4, x(end) + 1.6];                      % plain lines (yline always draws on top of text)
Rmax = (p0.Tjmax - p0.Tin)/O.q;
plot(ax, xl, Rmax*[1 1], '--', 'Color', C.ink1, 'LineWidth', 1);
text(ax, xl(2) - 0.05, Rmax, sprintf('T_{j,max} at %.1f W', O.q), 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', 'Color', C.ink1, 'FontSize', 8);
plot(ax, xl, O.Rtarget*[1 1], ':', 'Color', C.ink1, 'LineWidth', 1);
text(ax, xl(2) - 0.05, O.Rtarget, sprintf('%g K margin', p0.Tjmax - p0.Tin - O.Rtarget*O.q), ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Color', C.ink1, 'FontSize', 8);
for i = 1:numel(x)                             % drawn after the lines, so their background covers them
    text(ax, x(i), tot(i) + 0.015, sprintf('%.3f K/W\n%.1f \\circC', tot(i), T.Tj_C(i)), 'HorizontalAlignment', ...
        'center', 'VerticalAlignment', 'bottom', 'Color', C.ink2, 'FontSize', 9, 'BackgroundColor', C.surface, ...
        'Margin', 1);
end
tick = T.design + "\newline" + compose("%d x %.2f x %.1f mm", T.N_ch, T.w_mm, T.H_mm) + "\newline" + ...
    compose("base %.1f mm, ", T.tb_mm) + T.mat + "\newline" + compose("%.2f kPa", T.dP_kPa);
set(ax, 'XTick', x, 'XTickLabel', tick, 'TickLabelInterpreter', 'tex', 'XLim', [0.4, x(end) + 1.6], ...
    'YLim', [0, 1.2*max(tot)], 'XTickLabelRotation', 0, 'FontSize', 9);
ylabel(ax, 'Thermal resistance, junction to coolant inlet  [K/W]', 'Color', C.ink2);
lg = legend(flip(b), flip(names), 'Location', 'eastoutside', 'Box', 'off');
lg.TextColor = C.ink2;  lg.FontSize = 9;
title(ax, sprintf('Where the optimization gains come from (%s load, TSC, per-device clamping, %s)', O.op, O.tim), ...
    'Color', C.ink1);
subtitle(ax, 'Tick labels: channels x width x depth, base thickness, plate material, pressure drop at 10 L/min.', ...
    'Color', C.ink2);
end

function fig = plotSystemCurves(O, p0, C)
% Figure 10: cold-plate system curves (dP and T_j vs. flow) of the showcase designs.
T = O.sysCurves;  d = unique(T.design, 'stable');
fig = figure('Color', C.surface, 'Position', [60 60 1300 600]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax1 = nexttile(tl);  styleAxes(ax1, C);  hold(ax1, 'on');  ax1.YGrid = 'on';  ax1.XGrid = 'on';
ax2 = nexttile(tl);  styleAxes(ax2, C);  hold(ax2, 'on');  ax2.YGrid = 'on';  ax2.XGrid = 'on';
h = gobjects(numel(d), 1);
for i = 1:numel(d)
    m = T.design == d(i);  col = C.cat(i, :);
    plot(ax1, T.Vdot_Lmin(m), T.dP_kPa(m), '-', 'Color', col, 'LineWidth', 2);
    h(i) = plot(ax2, T.Vdot_Lmin(m), T.Tj_C(m), '-', 'Color', col, 'LineWidth', 2);
end
for ax = [ax1, ax2]
    xline(ax, p0.Vdot*60000, ':', sprintf('design flow %g L/min', p0.Vdot*60000), 'Color', C.ink2, 'FontSize', 8, ...
        'LabelVerticalAlignment', 'top', 'LabelOrientation', 'horizontal');
end
yt = [0.01 0.02 0.05 0.1 0.2 0.5 1 2 5 10 20 50 100];
yt = yt(yt >= 0.5*min(T.dP_kPa) & yt <= 2*max(T.dP_kPa));
set(ax1, 'YScale', 'log', 'YMinorTick', 'off', 'YMinorGrid', 'off', 'YTick', yt, 'YTickLabel', compose('%g', yt));
xlabel(ax1, 'Coolant flow  [L/min]', 'Color', C.ink2);
ylabel(ax1, 'Cold plate pressure drop  [kPa]', 'Color', C.ink2);
title(ax1, 'System curves (cold plate only)', 'Color', C.ink1, 'FontWeight', 'normal', 'FontSize', 10);
yline(ax2, p0.Tjmax, '--', 'Color', C.ink1, 'LineWidth', 1);                 % labels sit in the panel title
yline(ax2, p0.Tin + O.Rtarget*O.q, ':', 'Color', C.ink1, 'LineWidth', 1);
ylim(ax2, [5*floor(min(T.Tj_C)/5) - 5, min(5*ceil(max(T.Tj_C)/5) + 5, 230)]);
xlabel(ax2, 'Coolant flow  [L/min]', 'Color', C.ink2);
ylabel(ax2, sprintf('T_j at %.1f W per device  [\\circC]', O.q), 'Color', C.ink2);
title(ax2, sprintf('Junction temperature vs. flow (dashed: T_{j,max} = %g \\circC; dotted: %g K margin)', p0.Tjmax, ...
    p0.Tjmax - p0.Tin - O.Rtarget*O.q), 'Color', C.ink1, 'FontWeight', 'normal', 'FontSize', 10);
lg = legend(ax2, h, d, 'Box', 'off', 'Interpreter', 'none');
lg.Layout.Tile = 'east';  lg.TextColor = C.ink2;  lg.FontSize = 9;
title(tl, 'Selected designs vs. coolant flow: inputs for the pump-selection step', 'Color', C.ink1, 'FontWeight', 'bold');
subtitle(tl, ['Pressure drop covers channels, entrance and minor losses only. The rest of the coolant loop adds ', ...
    'its own curve before a pump curve is intersected.'], 'Color', C.ink2);
end

function fig = plotClusterLayout(Rc, iBest, ops, C)
% Figure 11: plan view of the plate for each flow orientation, with the T_j of every device at the
% first load (TSC, per-device clamping, best admissible TIM, baseline channels).
nO = numel(Rc);
Tall = cell2mat(cellfun(@(r) r.DevT.Tj_1200_C(r.DevT.config == "TSC clamped"), Rc, 'UniformOutput', false));
Tlo = min(Tall);  Thi = max(Tall);
tim = Rc{iBest}.DevT.TIM(find(Rc{iBest}.DevT.config == "TSC clamped", 1));
Wmax = max(cellfun(@(r) r.p0.Wcp, Rc))*1e3;  Lmax = max(cellfun(@(r) r.p0.L, Rc))*1e3;
fig = figure('Color', C.surface, 'Position', [60 60 1200 700]);
ax = axes(fig);  hold(ax, 'on');  axis(ax, 'equal');  axis(ax, 'off');   % one axes: both plates at one scale
for io = 1:nO
    r = Rc{io};  p = r.p0;  lay = p.layout;
    d = r.DevT(r.DevT.config == "TSC clamped", :);
    W = p.Wcp*1e3;  L = p.L*1e3;  x0 = (io - 1)*(Wmax + 40);          % panel offset [mm]
    rectangle(ax, 'Position', [x0 0 W L], 'FaceColor', C.grid, 'EdgeColor', C.muted, 'LineWidth', 1);
    for kk = 1:p.Nch - 1                                    % walls of the baseline channels (along the flow)
        plot(ax, x0 + kk*W/p.Nch*[1 1], [0 L], '-', 'Color', C.surface, 'LineWidth', 0.6);
    end
    if lay.longAlongY, tc = p.tab(2);  td = p.tab(1); else, tc = p.tab(1);  td = p.tab(2); end
    for kk = 1:height(d)
        xc = x0 + d.x_mm(kk);  yc = d.y_mm(kk);
        rectangle(ax, 'Position', [xc - lay.outX*500, yc - lay.outY*500, lay.outX*1e3, lay.outY*1e3], ...
            'EdgeColor', C.ink2, 'LineWidth', 0.75, 'LineStyle', '--');
        f = 0.1 + 0.8*(d.Tj_1200_C(kk) - Tlo)/max(Thi - Tlo, eps);     % position on the sequential ramp
        col = interp1(linspace(0, 1, size(C.seq, 1)), C.seq, f);
        if d.hottest(kk), ec = C.ink1;  lw = 2.5; else, ec = C.surface;  lw = 1; end
        rectangle(ax, 'Position', [xc - tc*500, yc - td*500, tc*1e3, td*1e3], 'FaceColor', col, ...
            'EdgeColor', ec, 'LineWidth', lw);
        if f > 0.55, tcol = C.surface; else, tcol = C.ink1; end
        text(ax, xc, yc, sprintf('%.1f', d.Tj_1200_C(kk)), 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', 'Color', tcol, 'FontSize', 9, 'FontWeight', 'bold');
    end
    plot(ax, x0 - [5 5], [0.15*L 0.85*L], '-', 'Color', C.ink2, 'LineWidth', 1.25);         % flow arrow
    plot(ax, x0 - 5, 0.85*L, '^', 'MarkerSize', 7, 'MarkerFaceColor', C.ink2, 'MarkerEdgeColor', C.ink2);
    text(ax, x0 - 8.5, L/2, 'coolant flow', 'Rotation', 90, 'HorizontalAlignment', 'center', 'Color', C.ink2, ...
        'FontSize', 9);
    hot = d(d.hottest, :);
    where = sprintf('row %d, column %d', hot.row(1), hot.column(1));
    if height(hot) > 1, where = sprintf('row %d, columns %s', hot.row(1), strjoin(string(hot.column.'), ' and ')); end
    tag = "";  if io == iBest, tag = " (used in Figures 1-10)"; end
    text(ax, x0 + W/2, Lmax + 10, r.label + tag, 'HorizontalAlignment', 'center', 'Color', C.ink1, 'FontSize', 10);
    text(ax, x0 + W/2, Lmax + 4.5, sprintf('Plate %.0f x %.0f mm, %d channels. Hottest: %.1f \\circC (%s)', W, L, ...
        p.Nch, hot.Tj_1200_C(1), where), 'HorizontalAlignment', 'center', 'Color', C.ink2, 'FontSize', 9);
end
set(ax, 'XLim', [-13, (nO - 1)*(Wmax + 40) + Wmax + 2], 'YLim', [-2, Lmax + 14]);
title(ax, sprintf('Junction temperature of each device at the %s load (%.1f W per device), 2 x 3 cluster', ...
    ops.short(1), ops.qDev(1)), 'Color', C.ink1);
subtitle(ax, {sprintf('TSC, per-device clamping, %s, baseline channels.', tim), ...
    'Dashed: package outlines. Filled: cooling tabs, darker = hotter. Heavy edge: hottest device.'}, 'Color', C.ink2);
end

function fig = plotRouteLayout(Rc, RT, ops, C)
% Figure 12: plan view of every coolant route (change C7) on one color scale, with the T_j of every device
% at the first load (TSC, per-device clamping, best admissible TIM, baseline channels). Each column
% shares a plate: straight passes on top, the serpentine on the same plate below.
nO = numel(Rc);
sel = @(r) r.DevT(r.DevT.config == "TSC clamped", :);
Tall = cell2mat(cellfun(@(r) sel(r).Tj_1200_C, Rc, 'UniformOutput', false));
Tlo = min(Tall);  Thi = max(Tall);
d1 = sel(Rc{1});  tim = d1.TIM(1);
Wmax = max(cellfun(@(r) r.p0.Wcp, Rc))*1e3;  Lmax = max(cellfun(@(r) r.p0.L, Rc))*1e3;
plates = unique(cellfun(@(r) r.p0.layout.rowsAlongFlow, Rc));
gapX = 48;  rowH = Lmax + 42;  tg = 6;          % panel pitch, turn gap at the divider ends [mm]
arr = {'Color', C.ink2, 'LineWidth', 1.25};                                % flow-path lines
mk  = {'MarkerSize', 7, 'MarkerFaceColor', C.ink2, 'MarkerEdgeColor', C.ink2};  % arrowheads
fig = figure('Color', C.surface, 'Position', [60 60 1150 1300]);
ax = axes(fig);  hold(ax, 'on');  axis(ax, 'equal');  axis(ax, 'off');  ax.Toolbar.Visible = 'off';
bound = strings(0);
for io = 1:nO
    r = Rc{io};  p = r.p0;  lay = p.layout;  d = sel(r);  n = lay.nPass;
    W = p.Wcp*1e3;  L = p.L*1e3;
    x0 = (find(plates == lay.rowsAlongFlow) - 1)*(Wmax + gapX);
    y0 = (~lay.serpentine)*rowH;
    rectangle(ax, 'Position', [x0 y0 W L], 'FaceColor', C.grid, 'EdgeColor', C.muted, 'LineWidth', 1);
    for kk = 1:p.Nch - 1                                    % walls of the baseline channels (along the flow)
        plot(ax, x0 + kk*W/p.Nch*[1 1], y0 + [0 L], '-', 'Color', C.surface, 'LineWidth', 0.6);
    end
    for k = 1:n - 1                                         % pass dividers; each leaves the turn gap where pass k exits
        if mod(k, 2) == 1, yy = [0, L - tg]; else, yy = [tg, L]; end
        plot(ax, x0 + k*W/n*[1 1], y0 + yy, '-', 'Color', C.ink2, 'LineWidth', 2.5);
    end
    if lay.longAlongY, tc = p.tab(2);  td = p.tab(1); else, tc = p.tab(1);  td = p.tab(2); end
    for kk = 1:height(d)
        xc = x0 + d.x_mm(kk);  yc = y0 + d.y_mm(kk);
        rectangle(ax, 'Position', [xc - lay.outX*500, yc - lay.outY*500, lay.outX*1e3, lay.outY*1e3], ...
            'EdgeColor', C.ink2, 'LineWidth', 0.75, 'LineStyle', '--');
        f = 0.1 + 0.8*(d.Tj_1200_C(kk) - Tlo)/max(Thi - Tlo, eps);
        col = interp1(linspace(0, 1, size(C.seq, 1)), C.seq, f);
        if d.hottest(kk), ec = C.ink1;  lw = 2.5; else, ec = C.surface;  lw = 1; end
        rectangle(ax, 'Position', [xc - tc*500, yc - td*500, tc*1e3, td*1e3], 'FaceColor', col, ...
            'EdgeColor', ec, 'LineWidth', lw);
        if f > 0.55, tcol = C.surface; else, tcol = C.ink1; end
        text(ax, xc, yc, sprintf('%.1f', d.Tj_1200_C(kk)), 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', 'Color', tcol, 'FontSize', 9, 'FontWeight', 'bold');
    end
    if n == 1                                               % straight pass: one arrow beside the plate
        plot(ax, x0 - [5 5], y0 + [0.15*L 0.85*L], '-', arr{:});
        plot(ax, x0 - 5, y0 + 0.85*L, '^', mk{:});
        text(ax, x0 - 8.5, y0 + L/2, 'coolant flow', 'Rotation', 90, 'HorizontalAlignment', 'center', ...
            'Color', C.ink2, 'FontSize', 9);
    else                                                    % serpentine: inlet, a turn arc per turn, outlet
        xp = x0 + ((1:n) - 0.5)*W/n;                        % pass centerlines
        plot(ax, xp(1)*[1 1], y0 - [10 1], '-', arr{:});
        plot(ax, xp(1), y0 - 1, '^', mk{:});
        text(ax, xp(1) + 2, y0 - 6, 'in', 'Color', C.ink2, 'FontSize', 9);
        t = linspace(0, pi, 60);
        for k = 1:n - 1
            xa = x0 + k*W/n - W/(2*n)*cos(t);              % from pass k's centerline over to pass k+1's
            if mod(k, 2) == 1
                ya = y0 + L + 1 + 7*sin(t);  hk = 'v';
            else
                ya = y0 - 1 - 7*sin(t);      hk = '^';
            end
            plot(ax, xa, ya, '-', arr{:});
            plot(ax, xa(end), ya(end), hk, mk{:});
        end
        if mod(n, 2) == 1                                   % the last pass runs +y and leaves at the top
            plot(ax, xp(n)*[1 1], y0 + L + [1 10], '-', arr{:});
            plot(ax, xp(n), y0 + L + 10, '^', mk{:});
            text(ax, xp(n) + 2, y0 + L + 6, 'out', 'Color', C.ink2, 'FontSize', 9);
        else                                                % the last pass runs -y and leaves at the bottom
            plot(ax, xp(n)*[1 1], y0 - [1 10], '-', arr{:});
            plot(ax, xp(n), y0 - 10, 'v', mk{:});
            text(ax, xp(n) + 2, y0 - 6, 'out', 'Color', C.ink2, 'FontSize', 9);
        end
    end
    b = RT(RT.route == r.label & RT.design == baseLabel(), :);
    hot = d(d.hottest, :);
    if n > 1
        where = strjoin(compose("pass %d, device %d", hot.pass, hot.station), "; ");
        if n == 2, short = "U-turn"; else, short = sprintf("%d-pass", n); end
        bound(end+1) = sprintf("%s %+.1f K", short, b.dTj_continued_K);   %#ok<AGROW>
        chans = sprintf('%d channels (%d per pass)', p.Nch, p.Nch/n);
    else
        where = sprintf('row %d, column %d', hot.row(1), hot.column(1));
        if height(hot) > 1, where = sprintf('row %d, columns %s', hot.row(1), strjoin(string(hot.column.'), ' and ')); end
        chans = sprintf('%d channels', p.Nch);
    end
    text(ax, x0 + W/2, y0 + Lmax + 25, r.label, 'HorizontalAlignment', 'center', 'Color', C.ink1, 'FontSize', 10);
    text(ax, x0 + W/2, y0 + Lmax + 19.5, sprintf('Plate %.0f x %.0f mm, %s, \\DeltaP %.2f kPa', W, L, chans, b.dP_kPa), ...
        'HorizontalAlignment', 'center', 'Color', C.ink2, 'FontSize', 9);
    text(ax, x0 + W/2, y0 + Lmax + 14.5, sprintf('Hottest: %.1f \\circC (%s)', hot.Tj_1200_C(1), where), ...
        'HorizontalAlignment', 'center', 'Color', C.ink2, 'FontSize', 9);
end
set(ax, 'XLim', [-13, (numel(plates) - 1)*(Wmax + gapX) + Wmax + 2], 'YLim', [-14, rowH + Lmax + 28]);
title(ax, sprintf('Junction temperature of each device by coolant route at the %s load (%.1f W per device)', ...
    ops.short(1), ops.qDev(1)), 'Color', C.ink1);
subtitle(ax, {sprintf('TSC, per-device clamping, %s, baseline channels (2 x 5 mm, base 3 mm, Al), 10 L/min; one color scale.', tim), ...
    'Dashed: package outlines. Filled: cooling tabs, darker = hotter. Heavy edge: hottest device. Heavy lines: pass dividers.', ...
    'Serpentines: plenum turns in the end margins; each pass re-develops after its turn.', ...
    char("Development continued through the turns instead (bound): hottest device " + strjoin(bound, ", ") + ".")}, ...
    'Color', C.ink2);
end

function fig = plotRouteFronts(Rc, RT, S, C)
% Figure 13: lowest T_j vs. dP for every coolant route (change C7): the optimized (nominal) fronts for each
% plate material, the baseline, the margin pick, and the continued-development bound of the serpentines.
mats = S.opt.materials;  nO = numel(Rc);  O1 = Rc{1}.O;  p0 = Rc{1}.p0;
yAll = cell2mat(cellfun(@(r) r.O.frontTable.Tj_C(r.O.frontTable.variant == r.O.variants(1)), Rc, 'UniformOutput', false));
ylo = 5*floor(min(yAll)/5) - 5;
fig = figure('Color', C.surface, 'Position', [60 60 1400 700]);
tl = tiledlayout(fig, 1, height(mats), 'TileSpacing', 'compact', 'Padding', 'compact');
h = gobjects(0);  lab = strings(0);
for m = 1:height(mats)
    ax = nexttile(tl);  styleAxes(ax, C);  hold(ax, 'on');  ax.YGrid = 'on';  ax.XGrid = 'on';
    ax.Toolbar.Visible = 'off';
    if m == 1, ax1 = ax; end
    for io = 1:nO
        R = Rc{io};  O = R.O;  col = C.cat(io, :);
        F = O.frontTable;  t = F(F.material == mats.name(m) & F.variant == O.variants(1), :);
        hl = plot(ax, t.dP_kPa, t.Tj_C, '-', 'Color', col, 'LineWidth', 2);
        if m == 1, h(end+1) = hl;  lab(end+1) = R.label; end %#ok<AGROW>
        T = RT(RT.route == R.label, :);
        if R.p0.layout.nPass > 1                          % bound: same designs, development continued
            c = T(startsWith(T.design, mats.short(m) + ":") | (T.design == baseLabel() & T.material == mats.name(m)), :);
            for i = 1:height(c)
                plot(ax, c.dP_kPa(i)*[1 1], [c.Tj_C(i), c.Tj_continued_C(i)], '-', 'Color', col, 'LineWidth', 0.75);
            end
            plot(ax, c.dP_kPa, c.Tj_continued_C, 'o', 'MarkerSize', 7, 'MarkerFaceColor', C.surface, ...
                'MarkerEdgeColor', col, 'LineWidth', 1.25);
        end
        b = T(T.design == baseLabel() & T.material == mats.name(m), :);
        plot(ax, b.dP_kPa, b.Tj_C, 'o', 'MarkerSize', 9, 'MarkerFaceColor', col, 'MarkerEdgeColor', C.ink1, 'LineWidth', 1);
        k = T(T.design == mats.short(m) + ": " + O.marginLabel, :);
        plot(ax, k.dP_kPa, k.Tj_C, 'd', 'MarkerSize', 10, 'MarkerFaceColor', col, 'MarkerEdgeColor', C.ink1, 'LineWidth', 1);
    end
    yline(ax, p0.Tjmax, '--', sprintf('T_{j,max} = %g \\circC', p0.Tjmax), 'Color', C.ink1, 'LineWidth', 1, ...
        'LabelHorizontalAlignment', 'right', 'FontSize', 9);
    yline(ax, p0.Tin + O1.Rtarget*O1.q, ':', sprintf('%g K margin', S.opt.marginK), 'Color', C.ink1, 'LineWidth', 1, ...
        'LabelHorizontalAlignment', 'right', 'FontSize', 9);
    set(ax, 'XScale', 'log', 'XLim', [0.1 S.opt.dPmax/1e3], 'XTick', [0.1 0.2 0.5 1 2 5 10 20 50], 'YLim', [ylo 195]);
    ax.XAxis.TickLabelFormat = '%g';
    title(ax, mats.name(m) + " plate", 'Color', C.ink1);
    xlabel(ax, sprintf('Cold plate pressure drop at %g L/min  [kPa]', p0.Vdot*60000), 'Color', C.ink2);
    if m == 1, ylabel(ax, sprintf('T_j of the hottest device at %.1f W (%s)  [\\circC]', O1.q, O1.op), 'Color', C.ink2); end
end
h(end+1) = plot(ax1, NaN, NaN, 'o', 'MarkerSize', 9, 'MarkerFaceColor', C.muted, 'MarkerEdgeColor', C.ink1);
lab(end+1) = "baseline channels (2 x 5 mm, base 3 mm)";
h(end+1) = plot(ax1, NaN, NaN, 'd', 'MarkerSize', 10, 'MarkerFaceColor', C.muted, 'MarkerEdgeColor', C.ink1);
lab(end+1) = sprintf("lowest-\\DeltaP design with the %g K margin", S.opt.marginK);
h(end+1) = plot(ax1, NaN, NaN, 'o', 'MarkerSize', 7, 'MarkerFaceColor', C.surface, 'MarkerEdgeColor', C.ink2, 'LineWidth', 1.25);
lab(end+1) = "serpentines, development continued through the turns (bound)";
lg = legend(ax1, h, lab, 'Box', 'off', 'NumColumns', 4);
lg.Layout.Tile = 'south';  lg.TextColor = C.ink2;  lg.FontSize = 9;
title(tl, sprintf('Coolant routes: lowest T_j vs. pressure drop at the %s load (TSC, per-device clamping, %s)', O1.op, O1.tim), ...
    'Color', C.ink1, 'FontWeight', 'bold');
subtitle(tl, {'Optimized channel count, width, depth and base thickness for each route (2 x 3 cluster, plate = cluster + 10 mm).', ...
    sprintf(['Serpentines: N_{ch}/n_{pass} channels carry the full flow; each pass re-develops after its plenum turn ', ...
    '(K_{turn} = %g per turn [A]).'], p0.Kturn), ...
    'Hollow markers: the same designs with the boundary layer developing over the whole path instead (thin lines join each pair).'}, ...
    'Color', C.ink2);
end

function fig = plotRouteBreakdown(RT, Rc, S, C)
% Figure 14: resistance breakdown of the key Al designs of every coolant route (change C7).
O1 = Rc{1}.O;  p0 = Rc{1}.p0;  a = S.opt.materials.short(1);
designs = [baseLabel(), a + ": " + O1.marginLabel, a + ": best, dP <= 5 kPa", ...
           a + ": " + sprintf("max margin, dP <= %g kPa", S.opt.dPmax/1e3)];
short   = ["baseline", "margin\newlinepick", "best\newline\leq 5 kPa", sprintf("best\\newline\\leq %g kPa", S.opt.dPmax/1e3)];
layers = {'Rjc', 'Rtim', 'R1D', 'Rsp', 'Rconv', 'Rcal'};
slots  = [1 3 4 5 6 7];                     % same layer colors as Figures 1 and 9
names  = ["R_{jc} package", "R_{TIM}", "R_{1D} base", "R_{sp} spreading", "R_{conv} channels", "R_{cal} coolant rise"];
nd = numel(designs);  nO = numel(Rc);
X = [];  Y = [];  tick = strings(0);  Tj = [];  grp = zeros(nO, 1);
for io = 1:nO
    T = RT(RT.route == Rc{io}.label, :);
    xs = (io - 1)*(nd + 1.2) + (1:nd);
    for j = 1:nd
        t = T(T.design == designs(j), :);
        if isempty(t), continue; end
        X(end+1, 1) = xs(j);                                   %#ok<AGROW>
        Y(end+1, :) = t{1, layers};                            %#ok<AGROW>
        Tj(end+1, 1) = t.Tj_C(1);                              %#ok<AGROW>
        tick(end+1) = short(j) + "\newline" + compose("%.3g kPa", t.dP_kPa(1));   %#ok<AGROW>
    end
    grp(io) = mean(xs);
end
tot = sum(Y, 2);
fig = figure('Color', C.surface, 'Position', [60 60 1450 700]);
ax = axes(fig);  styleAxes(ax, C);  hold(ax, 'on');  ax.YGrid = 'on';  ax.Toolbar.Visible = 'off';
b = bar(ax, X, Y, 0.7, 'stacked', 'EdgeColor', C.surface, 'LineWidth', 1);
for j = 1:numel(layers), b(j).FaceColor = C.cat(slots(j), :); end
xl = [0.3, max(X) + 0.7];
Rmax = (p0.Tjmax - p0.Tin)/O1.q;
plot(ax, xl, Rmax*[1 1], '--', 'Color', C.ink1, 'LineWidth', 1);
plot(ax, xl, O1.Rtarget*[1 1], ':', 'Color', C.ink1, 'LineWidth', 1);
for i = 1:numel(X)                                         % after the lines, so their background covers them
    text(ax, X(i), tot(i) + 0.012, sprintf('%.1f \\circC', Tj(i)), 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'Color', C.ink2, 'FontSize', 8, 'BackgroundColor', C.surface, 'Margin', 1);
end
% Line labels just outside the axes on the right, above the legend
text(ax, xl(2) + 0.15, Rmax, sprintf('T_{j,max} at %.1f W', O1.q), 'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'middle', 'Color', C.ink1, 'FontSize', 8, 'Clipping', 'off');
text(ax, xl(2) + 0.15, O1.Rtarget, sprintf('%g K margin', S.opt.marginK), 'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'middle', 'Color', C.ink1, 'FontSize', 8, 'Clipping', 'off');
ytop = 0.1*ceil(11.5*max(tot));              % about 15 % headroom, rounded up to 0.1 K/W
for io = 1:nO                                 % route headings between the top gridline and the top edge
    text(ax, grp(io), ytop - 0.025, Rc{io}.label, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'Color', C.ink1, 'FontSize', 10, 'FontWeight', 'bold', 'BackgroundColor', C.surface, 'Margin', 1);
end
set(ax, 'XTick', X, 'XTickLabel', tick, 'TickLabelInterpreter', 'tex', 'XLim', xl, 'YLim', [0, ytop], ...
    'YTick', 0:0.2:ytop, 'XTickLabelRotation', 0, 'FontSize', 8);
ylabel(ax, 'Thermal resistance, junction to coolant inlet  [K/W]', 'Color', C.ink2);
lg = legend(flip(b), flip(names), 'Location', 'eastoutside', 'Box', 'off');
lg.TextColor = C.ink2;  lg.FontSize = 9;
title(ax, sprintf('Where each coolant route gains or loses (%s load, TSC, per-device clamping, %s, Al plates)', O1.op, O1.tim), ...
    'Color', C.ink1);
subtitle(ax, 'Hottest device of each design. Tick labels: design, pressure drop at 10 L/min. Labels above the bars: T_j.', ...
    'Color', C.ink2);
end


%% ===========================================================================
%  Pump selection (Sec. 8, pump_selection_spec.tex)
%  ===========================================================================

function P = pumpStudy(S, Rc, RT, ops, cfgs, rows)
% Pump curve x loop system curve -> operating flow -> T_j for the spec's candidate designs (Sec. 5),
% at the optimization load (TSC, per-device clamping, best admissible TIM):
%   dP_sys(V) = dP_cp(V) + dP_loop,ref (V/V_ref)^2,   dP_p(V; s) = s^2 dP_p(V/s),   dP_p = dP_sys.
fprintf('\n=== Pump selection (pump_selection_spec.tex) ===\n');
pumpTests();
q    = ops.qDev(S.opt.iOp);
iP   = find(cfgs.short == "TSC clamped");
pr   = Rc{1}.p0;
Tlim = pr.Tjmax - S.opt.marginK;
Tcool = pr.Tin + pr.Ndev*q/(pr.rho*S.pump.Vref*pr.cp);     % coolant leaving the plate at V_ref [C]

% Pump curves: digitized points, fit, checks, admissibility (spec Secs. 2-4)
PC = loadPumpCurves(pumpCatalog(), fullfile(S.here, S.pump.csv));
for k = 1:numel(PC)
    PC(k).fit = fitPumpCurve(PC(k).Q, PC(k).dp, PC(k).rated, PC(k).name);
    [PC(k).admissible, PC(k).why] = pumpAdmissible(PC(k), Tcool, S.pump.tempMargin);
end

% Designs: the route table's designs, rebuilt the same way; each must reproduce its table row
D = struct('route', {}, 'design', {}, 'material', {}, 'p', {}, 'd', {}, 'up', {}, 'info', {});
for i = 1:size(S.pump.designs, 1)
    route = S.pump.designs(i, 1);  dname = S.pump.designs(i, 2);
    io = find(cellfun(@(r) r.label == route, Rc), 1);
    if isempty(io), error('coldPlateStudy:pump', 'Route "%s" not found.', route); end
    list = routeDesignList(Rc{io}, S);
    j = find([list{:, 1}] == dname, 1);
    if isempty(j), error('coldPlateStudy:pump', 'Design "%s" not found on route "%s".', dname, route); end
    p = applyArch(Rc{io}.p0, "TSC", "none");  p.kcp = list{j, 4};
    up = upstreamResistance(Rc{io}.p0, cfgs, rows, iP);
    info = struct('route', route, 'passes', Rc{io}.p0.layout.nPass, 'design', dname, 'material', list{j, 2});
    rec10 = designRecord(p, list{j, 3}, up, q, info);               % at V_ref = 10 L/min
    t = RT(RT.route == route & RT.design == dname, :);
    if height(t) ~= 1 || rec10.dP_kPa ~= t.dP_kPa || rec10.Tj_C ~= t.Tj_C
        error('coldPlateStudy:pump', 'Design "%s" (%s) does not reproduce the route table.', dname, route);
    end
    D(end+1) = struct('route', route, 'design', dname, 'material', list{j, 2}, 'p', p, ...
        'd', list{j, 3}, 'up', up, 'info', info);                                         %#ok<AGROW>
end
fprintf('  PASS: %d designs reproduce the route table at %g L/min (dP and T_j identical)\n', numel(D), S.pump.Vref*60000);

% Operating points: design x pump x rest-of-loop pressure drop
L = 1/60000;  recs = {};  nRes = 0;
for i = 1:numel(D)
    TjAt = @(V) pumpTj(D(i), V, q);
    for k = 1:numel(PC)
        f = PC(k).fit;
        for dPl = S.pump.loopRef
            sys = @(V) systemCurve(D(i).p, D(i).d, dPl, S.pump.Vref, V);
            op = operatingPoint(f, 1, sys);
            r = struct('route', D(i).route, 'design', D(i).design, 'material', D(i).material, ...
                'pump', PC(k).name, 'pump_class', PC(k).class, 'admissible', PC(k).admissible, ...
                'dPloop_ref_kPa', dPl/1e3, 'Vdot_Lmin', NaN, 'dP_kPa', NaN, 'dPcp_kPa', NaN, ...
                'dPloop_kPa', NaN, 'Re', NaN, 'regime', "-", 'u_m_s', NaN, 'Tj_C', NaN, 'margin_K', NaN, ...
                'meets_margin', false, 'Phyd_W', NaN, 'eta', NaN, 'Pel_W', NaN, 'Pel_basis', "-", ...
                'Pel_max_datasheet_W', PC(k).Vcurve*PC(k).Imax, 's_opt', NaN, 'Vdot_sopt_Lmin', NaN, ...
                'Pel_sopt_W', NaN, 'mass_kg', PC(k).mass, 'flags', "-");
            fl = strings(0);
            if op.flag ~= "ok", fl(end+1) = op.flag; end                                  %#ok<AGROW>
            if op.flag == "ok"
                pv = D(i).p;  pv.Vdot = op.V;
                [rec, mr] = designRecord(pv, D(i).d, D(i).up, q, D(i).info);
                dPloop = dPl*(op.V/S.pump.Vref)^2;
                res = op.dP - (mr.dP + dPloop);
                nRes = max(nRes, abs(res)/max(op.dP, 1e3));
                [Phyd, Pel, eta, basis] = pumpPower(PC(k), op, S.pump.etaDefault);
                r.Vdot_Lmin = op.V/L;  r.dP_kPa = op.dP/1e3;  r.dPcp_kPa = mr.dP/1e3;  r.dPloop_kPa = dPloop/1e3;
                r.Re = rec.Re;  r.regime = rec.regime;  r.u_m_s = rec.u_m_s;
                r.Tj_C = rec.Tj_C;  r.margin_K = rec.margin_K;  r.meets_margin = rec.Tj_C <= Tlim;
                r.Phyd_W = Phyd;  r.eta = eta;  r.Pel_W = Pel;  r.Pel_basis = basis;
                if op.nRoots > 1, fl(end+1) = "multiple_roots"; end                       %#ok<AGROW>
                if rec.flag_highU, fl(end+1) = "high_velocity"; end                       %#ok<AGROW>
                if r.meets_margin                                                        % optional: lowest adequate speed
                    [s, opS] = lowestSpeed(f, sys, TjAt, Tlim, S.pump.sRange);
                    r.s_opt = s;  r.Vdot_sopt_Lmin = opS.V/L;  r.Pel_sopt_W = opS.V*opS.dP/eta;
                end
            end
            if ~PC(k).fluidMatch, fl(end+1) = "fluid_mismatch"; end                     %#ok<AGROW>
            if f.rising, fl(end+1) = "rising_fit"; end                                    %#ok<AGROW>
            if ~PC(k).admissible, fl(end+1) = "inadmissible (" + PC(k).why + ")"; end  %#ok<AGROW>
            if ~isempty(fl), r.flags = strjoin(fl, "; "); end
            recs{end+1} = r;                                                             %#ok<AGROW>
        end
    end
end
if nRes > 1e-6
    error('coldPlateStudy:pump', 'An operating point misses dP_p = dP_sys by %.2g (relative).', nRes);
end
fprintf('  PASS: every operating point satisfies dP_p = dP_cp + dP_loop (largest residual %.1e relative)\n', nRes);
T = struct2table([recs{:}]');

% Ranking per design and loop: admissible pumps that keep the margin, by electrical power, then mass
A = T(T.admissible & T.meets_margin, :);
R = table();
if ~isempty(A)
    G = unique(A(:, {'route', 'design', 'dPloop_ref_kPa'}), 'stable');
    parts = cell(height(G), 1);
    for g = 1:height(G)
        t = A(A.route == G.route(g) & A.design == G.design(g) & A.dPloop_ref_kPa == G.dPloop_ref_kPa(g), :);
        t = sortrows(t, {'Pel_W', 'mass_kg'});
        parts{g} = [t(:, {'route', 'design', 'material', 'dPloop_ref_kPa'}), table((1:height(t))', ...
            'VariableNames', {'rank'}), t(:, {'pump', 'Pel_W', 'mass_kg', 'Vdot_Lmin', 'Tj_C', 'margin_K', ...
            's_opt', 'Vdot_sopt_Lmin', 'Pel_sopt_W', 'flags'})];
    end
    R = vertcat(parts{:});
end

% Overlay data (Fig. 15): system curves of the overlay route's designs on a flow grid
V = (0.5:0.5:60)*L;
sel = find([D.route] == S.pump.overlayRoute);
O.route = S.pump.overlayRoute;  O.designs = [D(sel).design];  O.V_Lmin = V/L;
O.dPsys_kPa = cell(numel(sel), 1);
for a = 1:numel(sel)
    M = zeros(numel(S.pump.loopRef), numel(V));
    for l = 1:numel(S.pump.loopRef)
        M(l, :) = arrayfun(@(v) systemCurve(D(sel(a)).p, D(sel(a)).d, S.pump.loopRef(l), S.pump.Vref, v), V)/1e3;
    end
    O.dPsys_kPa{a} = M;
end

P = struct('catalog', PC, 'fits', pumpFitTable(PC), 'ops', T, 'ranking', R, 'overlay', O, ...
    'Tcool', Tcool, 'Tlim', Tlim, 'q', q, 'designs', D);   % designs: reused by finalDesign (Sec. 3c)
end

function PC = pumpCatalog()
% The spec's four pumps (Sec. 4) with their data-sheet metadata. Rated points: [flow low, flow high
% (L/min), pressure (kPa)]. Sources: [1] Davies Craig catalogue p. 15 (EWP.pdf); [2] Pierburg CWA50
% data sheet (CWA50_EN.pdf); [3] Pierburg CWA100 data sheet (CWA100_EN.pdf); [4] EMP WP32 data sheet
% (WP32-Water-Pump-2021-1.pdf). The digitized curves are in pumps.csv.
mk = @(name, maker, cls, src, cfl, match, Vc, spd, fT, sV, gly, gnote, mass, rated, Imax) struct( ...
    'name', name, 'maker', maker, 'class', cls, 'source', src, 'curveFluid', cfl, 'fluidMatch', match, ...
    'Vcurve', Vc, 'speed', spd, 'fluidT', fT, 'supplyV', sV, 'glycol', gly, 'glycolNote', gnote, ...
    'mass', mass, 'rated', rated, 'Imax', Imax);
PC = [ ...
    mk("EBP15", "Davies Craig", "aftermarket booster", "EWP.pdf (catalogue p. 15), curve @ 13.0 V [1]", ...
       "not stated", false, 13.0, "full (13.0 V)", [-40 120], [9 15], false, ...
       "not stated on the catalogue page", 0.245, [15 15 10], 1.3)
    mk("CWA50", "Pierburg", "main EV coolant pump", "CWA50_EN.pdf p. 2, diagram @ 80 C, 12.5 V, 50/50 [2]", ...
       "50/50 water-glycol, 80 C", true, 12.5, "full (PWM), 12.5 V", [-40 110], [8 16], true, ...
       "water/glycol mixtures (data sheet)", 1.0, [25 25 53; 35 35 25], 7.0)
    mk("CWA100", "Pierburg", "main EV coolant pump", "CWA100_EN.pdf p. 2, diagram @ 80 C, 12.5 V, 50/50 [3]", ...
       "50/50 water-glycol, 80 C", true, 12.5, "full (PWM), 12.5 V", [-40 110], [8 16], true, ...
       "water/glycol mixtures (data sheet)", 1.0, [30 35 75; 40 45 50], 8.5)
    mk("WP32", "EMP / Concentric", "severe-duty commercial EV", ...
       "WP32-Water-Pump-2021-1.pdf p. 2, metric chart, 4600 rpm 14 V curve [4]", "not stated", false, 14, ...
       "4600 rpm", [-40 95], [9 18], false, "not stated in the data sheet", 6.5*0.45359237, zeros(0, 3), 25)];
end

function PC = loadPumpCurves(PC, file)
% Digitized full-speed points from pumps.csv (digitizePumpCurves.m), converted to SI (spec Sec. 3).
T = readtable(file, 'TextType', 'string');
for k = 1:numel(PC)
    t = T(T.pump == PC(k).name & T.curve == "full speed", :);
    if height(t) < 8
        error('coldPlateStudy:pump', '%s: %d digitized points; the spec asks for at least 8.', PC(k).name, height(t));
    end
    t = sortrows(t, 'flow_Lmin');
    PC(k).Q  = t.flow_Lmin/60000;     % L/min -> m^3/s
    PC(k).dp = t.dp_kPa*1e3;          % kPa -> Pa
    PC(k).I  = t.current_A;           % A; NaN where the data sheet gives no current curve
end
end

function [ok, why] = pumpAdmissible(pc, Tcool, margin)
% Admissibility filter of spec Sec. 4, applied as written.
w = strings(0);
if pc.fluidT(2) < Tcool + margin, w(end+1) = sprintf("rated fluid T %g C < %.0f C", pc.fluidT(2), Tcool + margin); end
if pc.fluidT(1) > -40, w(end+1) = "not rated down to -40 C"; end
if pc.supplyV(1) > 12 || pc.supplyV(2) < 12, w(end+1) = "no 12 V supply"; end
if numel(pc.Q) < 8 && size(pc.rated, 1) < 2, w(end+1) = "no curve or two rated points"; end
if ~pc.glycol, w(end+1) = "glycol compatibility not stated"; end
ok = isempty(w);
why = strjoin(w, "; ");
if ok, why = "-"; end
end

function f = fitPumpCurve(Q, dp, rated, name)
% Least-squares quadratic dP_p = c0 + c1 V + c2 V^2 (SI) through the digitized full-speed points,
% valid only on their flow range (spec Sec. 2). Checks: every stated rated point within 10 % (the
% fitted flow at the stated pressure inside the stated flow range +-10 %; error otherwise) and a
% non-increasing fit (flag `rising` if it rises by more than 1 % of the shut-off pressure).
Q = Q(:);  dp = dp(:);
X = [ones(size(Q)), Q, Q.^2];
f.c = X\dp;
f.Qmin = min(Q);  f.Qmax = max(Q);
res = X*f.c - dp;
f.rms = sqrt(mean(res.^2));  f.maxErr = max(abs(res));
Vg = linspace(f.Qmin, f.Qmax, 401);  dg = pumpCurve(f, Vg);
f.rise = max(dg - cummin(dg));
f.rising = f.rise > 0.01*max(dp);
f.rated = rated;  f.ratedQ = NaN(size(rated, 1), 1);  f.ratedOK = false(size(rated, 1), 1);
for i = 1:size(rated, 1)
    Pr = rated(i, 3)*1e3;
    j = find(dg(1:end-1) >= Pr & dg(2:end) < Pr, 1, 'last');       % falling crossing of the stated pressure
    if ~isempty(j), f.ratedQ(i) = interp1(dg(j:j+1), Vg(j:j+1), Pr)*60000; end
    f.ratedOK(i) = f.ratedQ(i) >= 0.9*rated(i, 1) && f.ratedQ(i) <= 1.1*rated(i, 2);
end
if ~all(f.ratedOK)
    error('coldPlateStudy:pump', '%s: the fitted curve misses a stated rated point by more than 10 %%.', name);
end
end

function dp = pumpCurve(f, V, s)
% Pump pressure rise at flow V and speed ratio s (affinity laws, spec Sec. 2):
% dP_p(V; s) = s^2 dP_p(V/s) = c0 s^2 + c1 s V + c2 V^2, valid for V in [s V_min, s V_max].
if nargin < 3, s = 1; end
dp = f.c(1)*s^2 + f.c(2)*s*V + f.c(3)*V.^2;
end

function [dPsys, r] = systemCurve(p, d, dPloopRef, Vref, V)
% Loop system curve (spec Sec. 2): the cold plate from this model at flow V, plus the rest of the loop
% as one quadratic loss dP_loop,ref (V/V_ref)^2. At zero flow there is no loss (the model's laminar
% friction factor is undefined there), which matters for curves that start at shut-off.
if V <= 0, dPsys = 0;  r = struct();  return; end
p.Nch = d.N;  p.w = d.w;  p.H = d.H;  p.tb = d.tb;  p.Vdot = V;
r = coldPlateModel(p);
dPsys = r.dP + dPloopRef*(V/Vref)^2;
end

function Tj = pumpTj(Di, V, q)
% T_j of the hottest device at flow V (same arithmetic as designRecord).
[~, r] = systemCurve(Di.p, Di.d, 0, 1, V);
Tj = Di.p.Tin + q*(Di.up.Rjc + Di.up.Rpcb + Di.up.Rtim + r.Rrest);
end

function op = operatingPoint(f, s, sys, nScan)
% Root of g(V) = dP_p(V; s) - dP_sys(V) on the pump's data range at speed s (spec Sec. 2): a scan finds
% the bracket (and counts sign changes), then bisection. The pump curve is never extrapolated:
% pump_too_weak if g < 0 at the lowest data flow, off_curve if g > 0 at the highest.
if nargin < 4, nScan = 25; end
lo = s*f.Qmin;  hi = s*f.Qmax;
V = linspace(lo, hi, nScan);
g = zeros(size(V));
for i = 1:nScan, g(i) = pumpCurve(f, V(i), s) - sys(V(i)); end
op = struct('V', NaN, 'dP', NaN, 'flag', "ok", 'nRoots', nnz(diff(sign(g)) ~= 0));
if g(1) < 0, op.flag = "pump_too_weak"; return; end
if g(end) > 0, op.flag = "off_curve"; return; end
j = find(g(1:end-1) >= 0 & g(2:end) < 0, 1);
if isempty(j), j = find(g(1:end-1) >= 0 & g(2:end) <= 0, 1); end   % root exactly at a scan point
a = V(j);  b = V(j + 1);
while b - a > 1e-9*hi
    m = (a + b)/2;
    if pumpCurve(f, m, s) - sys(m) >= 0, a = m; else, b = m; end
end
op.V = (a + b)/2;
op.dP = pumpCurve(f, op.V, s);
end

function [s, op] = lowestSpeed(f, sys, TjAt, Tlim, sRange)
% Lowest speed ratio in sRange whose operating point keeps T_j <= Tlim (spec Sec. 2, optional):
% bisection, since the flow (and the cooling) rises with s. NaN if full speed already fails.
[pass, op] = speedOK(f, 1, sys, TjAt, Tlim);
s = NaN;
if ~pass, return; end
[pass, opLo] = speedOK(f, sRange(1), sys, TjAt, Tlim);
if pass, s = sRange(1);  op = opLo;  return; end
lo = sRange(1);  hi = 1;
while hi - lo > 1e-4
    m = (lo + hi)/2;
    [pass, om] = speedOK(f, m, sys, TjAt, Tlim);
    if pass, hi = m;  op = om; else, lo = m; end
end
s = hi;
end

function [pass, op] = speedOK(f, s, sys, TjAt, Tlim)
op = operatingPoint(f, s, sys, 15);
pass = op.flag == "ok" && TjAt(op.V) <= Tlim;
end

function [Phyd, Pel, eta, basis] = pumpPower(pc, op, etaDefault)
% Hydraulic and electrical power at the full-speed operating point (spec Sec. 2): the data sheet's
% voltage x current where a current curve is given (EBP15), otherwise eta = etaDefault [A].
Phyd = op.V*op.dP;
if any(~isnan(pc.I))
    Pel = pc.Vcurve*interp1(pc.Q, pc.I, op.V, 'linear');
    eta = Phyd/Pel;  basis = "V x I (data-sheet current curve)";
else
    eta = etaDefault;  Pel = Phyd/eta;  basis = sprintf("eta = %g [A]", etaDefault);
end
end

function T = pumpFitTable(PC)
% One row per pump: source, conditions, admissibility, fit (in kPa and L/min) and rated-point checks.
L = 1/60000;  recs = {};
for k = 1:numel(PC)
    c = PC(k);  f = c.fit;
    chk = strings(0);
    for i = 1:size(c.rated, 1)
        if c.rated(i, 1) == c.rated(i, 2), qs = sprintf("%g", c.rated(i, 1)); else, qs = sprintf("%g-%g", c.rated(i, 1:2)); end
        chk(end+1) = sprintf("%s L/min @ %g kPa: fit %.1f L/min (%s)", qs, c.rated(i, 3), f.ratedQ(i), ...
            passMarkWord(f.ratedOK(i)));                                                 %#ok<AGROW>
    end
    if isempty(chk), chk = "no rated points given"; end
    recs{end+1} = struct('pump', c.name, 'maker', c.maker, 'class', c.class, 'source', c.source, ...
        'curve_fluid', c.curveFluid, 'V_curve', c.Vcurve, 'speed', c.speed, 'fluid_T_min_C', c.fluidT(1), ...
        'fluid_T_max_C', c.fluidT(2), 'supply_V_min', c.supplyV(1), 'supply_V_max', c.supplyV(2), ...
        'glycol_stated', c.glycol, 'glycol_note', c.glycolNote, 'mass_kg', c.mass, 'I_max_A', c.Imax, ...
        'n_points', numel(c.Q), 'flow_min_Lmin', f.Qmin/L, 'flow_max_Lmin', f.Qmax/L, ...
        'c0_kPa', f.c(1)/1e3, 'c1_kPa_per_Lmin', f.c(2)*L/1e3, 'c2_kPa_per_Lmin2', f.c(3)*L^2/1e3, ...
        'fit_rms_kPa', f.rms/1e3, 'fit_max_err_kPa', f.maxErr/1e3, 'rising_fit', f.rising, ...
        'rated_checks', strjoin(chk, "; "), 'admissible', c.admissible, 'inadmissible_reason', c.why);   %#ok<AGROW>
end
T = struct2table([recs{:}]');
end

function s = passMarkWord(tf)
if tf, s = "pass"; else, s = "FAIL"; end
end

function pumpTests()
% Solver, fit and affinity-law checks of spec Secs. 2 and 6; error() on failure.
L = 1/60000;
% (a) Spec regression: dP_p = 50 - 0.25 V^2, dP_sys = 0.20 V^2 (kPa, V in L/min) -> V* = sqrt(50/0.45)
f = struct('c', [50e3; 0; -0.25e3/L^2], 'Qmin', 0, 'Qmax', 14*L);
op = operatingPoint(f, 1, @(V) 0.20e3*(V/L)^2);
Vx = sqrt(50/0.45);  Px = 0.20*Vx^2;
ok = checkLine(sprintf('solver regression (spec): V* = %.4f L/min (exact %.4f)', op.V/L, Vx), abs(op.V/L/Vx - 1), 1e-3);
ok = checkLine(sprintf('solver regression (spec): dP* = %.3f kPa (exact %.3f)', op.dP/1e3, Px), abs(op.dP/1e3/Px - 1), 1e-3) && ok;
% (b) Fit: the points of a known quadratic return its coefficients
c = [70e3; -2e8; -3e11];  Q = linspace(2, 40, 9)'*L;
g = fitPumpCurve(Q, c(1) + c(2)*Q + c(3)*Q.^2, zeros(0, 3), "test");
ok = checkLine('pump fit: known quadratic recovered', max(abs(g.c./c - 1)), 1e-9) && ok;
% (c) Affinity laws: s = 1 is the base curve; at s = 0.5, half the flow gives a quarter of the pressure
V = 20*L;
ok = checkLine('affinity laws: s = 1 gives the base curve', abs(pumpCurve(g, V, 1)/pumpCurve(g, V) - 1), 1e-12) && ok;
ok = checkLine('affinity laws: dP(V/2; s = 0.5) = dP(V)/4', abs(pumpCurve(g, V/2, 0.5)/(pumpCurve(g, V)/4) - 1), 1e-12) && ok;
% (d) Flags: never extrapolate
weak   = operatingPoint(f, 1, @(V) 100e3 + 0*V);
strong = operatingPoint(f, 1, @(V) 0*V);
ok = checkLine('flag pump_too_weak (system above the pump at the lowest data flow)', double(weak.flag ~= "pump_too_weak"), 0) && ok;
ok = checkLine('flag off_curve (pump above the system at the highest data flow)', double(strong.flag ~= "off_curve"), 0) && ok;
if ok
    fprintf('  PASS: pump solver, fit and affinity-law checks.\n');
else
    error('coldPlateStudy:pump', 'One or more pump checks failed (see above).');
end
end

function printPumpStudy(P, S)
% Console summary of Sec. 8.
F = P.fits;
fprintf('\n  Pump curves (digitized, quadratic fit on the data range; admissibility per spec Sec. 4, outlet %.1f C + %g K):\n', ...
    P.Tcool, S.pump.tempMargin);
for k = 1:height(F)
    rs = "";  if F.rising_fit(k), rs = ", fit rises over part of its range"; end
    fprintf('  %-7s %5.1f-%5.1f L/min, fit at 0 flow %5.1f kPa, fit RMS %.2f kPa (max %.2f)%s\n', F.pump(k), ...
        F.flow_min_Lmin(k), F.flow_max_Lmin(k), F.c0_kPa(k), F.fit_rms_kPa(k), F.fit_max_err_kPa(k), rs);
    fprintf('          rated: %s\n', F.rated_checks(k));
    if F.admissible(k)
        fprintf('          admissible\n');
    else
        fprintf('          NOT admissible: %s (computed, not ranked or drawn)\n', F.inadmissible_reason(k));
    end
end
fprintf('  No data sheet gives curves at several speeds: the affinity laws are applied without a data check.\n');
T = P.ops;  R = P.ranking;  pumps = F.pump';
fprintf('\n  Operating points at full speed: flow [L/min] / T_j [C] ("+" = keeps the %g K margin; * = not admissible)\n', S.opt.marginK);
lab = pumps;  lab(~F.admissible') = lab(~F.admissible') + "*";
fprintf('  %-44s %5s |%s| best admissible pump (P_el; lowest adequate speed)\n', 'design', 'loop', ...
    strjoin(compose(" %-17s", lab), ""));
for i = 1:size(S.pump.designs, 1)
    for dPl = S.pump.loopRef/1e3
        line = "";
        for pmp = pumps
            t = T(T.route == S.pump.designs(i, 1) & T.design == S.pump.designs(i, 2) & T.pump == pmp & T.dPloop_ref_kPa == dPl, :);
            if isnan(t.Vdot_Lmin)
                cell1 = extractBefore(t.flags + ";", ";");
            else
                mark = "";  if t.meets_margin, mark = "+"; end
                cell1 = sprintf("%5.1f / %5.1f%s", t.Vdot_Lmin, t.Tj_C, mark);
            end
            line = line + sprintf(" %-17s", cell1);
        end
        b = R;
        if ~isempty(R), b = R(R.route == S.pump.designs(i, 1) & R.design == S.pump.designs(i, 2) & R.dPloop_ref_kPa == dPl & R.rank == 1, :); end
        if isempty(b)
            best = "none keeps the margin";
        else
            best = sprintf("%s (%.1f W; s = %.2f, %.2f W)", b.pump, b.Pel_W, b.s_opt, b.Pel_sopt_W);
        end
        fprintf('  %-44s %3g kPa|%s| %s\n', S.pump.designs(i, 1) + ": " + S.pump.designs(i, 2), dPl, line, best);
    end
end
fprintf('  Data-sheet V x I_max: %s.\n', strjoin(compose("%s %.0f W", F.pump, F.V_curve.*F.I_max_A), ", "));
fprintf(['  Caveats: dP_loop,ref is unsourced [A] and will likely decide the ranking. P_el uses eta = %g [A]\n' ...
         '  where no current curve is given (CWA, WP32): it can fall far below the real draw at low-pressure\n' ...
         '  points and exceed V x I_max at high-pressure points, so the P_el ranking is indicative only.\n' ...
         '  s = %g is the floor of the speed search [A], and the P_el at the lowest speed keeps the\n' ...
         '  full-speed efficiency [A]. Curves are typical values (Pierburg: reduced speed below 0 C or\n' ...
         '  12.5 V). Not modeled: NPSH, air entrainment, pumps in series/parallel, the shared-loop branch\n' ...
         '  pressure.\n'], S.pump.etaDefault, S.pump.sRange(1));
end

function fig = plotPumpOverlay(P, S, C)
% Figure 15 (spec Sec. 6, output 1): Fig. 10's left panel extended. For each rest-of-loop pressure drop,
% the loop system curves of the overlay route's designs, the admissible pumps at full speed (data
% range only) and the operating points.
O = P.overlay;  nL = numel(S.pump.loopRef);
adm = find([P.catalog.admissible]);
styles = {'-', '--', ':', '-.'};  marks = {'o', 's', '^', 'v'};
% Designs with the same channels have the same system curve (it does not depend on the plate
% material or base): draw it once, under a merged label.
keep = true(1, numel(O.designs));  names = O.designs;
same = @(M, N) max(abs(M(:) - N(:))) <= 1e-6*max(abs(N(:)));      % equal to refinement round-off
for i = 2:numel(O.designs)
    j = find(keep(1:i-1) & cellfun(@(M) same(M, O.dPsys_kPa{i}), O.dPsys_kPa(1:i-1)'), 1);
    if isempty(j), continue; end
    keep(i) = false;
    a = split(names(j), ": ");  b = split(O.designs(i), ": ");
    if numel(a) == 2 && numel(b) == 2 && a(2) == b(2)
        names(j) = a(1) + " & " + b(1) + ": " + a(2) + " (same channels)";
    else
        names(j) = names(j) + " = " + O.designs(i);
    end
end
fig = figure('Color', C.surface, 'Position', [60 60 1350 950]);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
h = gobjects(0);  lab = strings(0);
for l = 1:nL
    ax = nexttile(tl);  styleAxes(ax, C);  hold(ax, 'on');  ax.XGrid = 'on';  ax.YGrid = 'on';
    ax.Toolbar.Visible = 'off';
    if l == 1, ax1 = ax; end
    for i = find(keep)
        hl = plot(ax, O.V_Lmin, O.dPsys_kPa{i}(l, :), '-', 'Color', C.cat(i, :), 'LineWidth', 1.75);
        if l == 1, h(end+1) = hl;  lab(end+1) = names(i); end                            %#ok<AGROW>
    end
    for a = 1:numel(adm)
        pc = P.catalog(adm(a));  f = pc.fit;
        Vk = linspace(f.Qmin, f.Qmax, 200);
        hl = plot(ax, Vk*60000, pumpCurve(f, Vk)/1e3, styles{a}, 'Color', C.ink1, 'LineWidth', 2.25);
        if l == 1, h(end+1) = hl;  lab(end+1) = sprintf("%s at full speed (%g V)", pc.name, pc.Vcurve); end  %#ok<AGROW>
        for i = find(keep)
            t = P.ops(P.ops.route == O.route & P.ops.design == O.designs(i) & P.ops.pump == pc.name & ...
                P.ops.dPloop_ref_kPa == S.pump.loopRef(l)/1e3, :);
            if ~isnan(t.Vdot_Lmin)
                plot(ax, t.Vdot_Lmin, t.dP_kPa, marks{a}, 'MarkerSize', 9, 'MarkerFaceColor', C.cat(i, :), ...
                    'MarkerEdgeColor', C.ink1, 'LineWidth', 1);
            end
        end
    end
    set(ax, 'XLim', [0 60], 'YLim', [0 110]);
    title(ax, sprintf('\\DeltaP_{loop,ref} = %g kPa at %g L/min', S.pump.loopRef(l)/1e3, S.pump.Vref*60000), 'Color', C.ink1);
    xlabel(ax, 'Coolant flow  [L/min]', 'Color', C.ink2);
    ylabel(ax, 'Pressure rise / loss  [kPa]', 'Color', C.ink2);
end
for a = 1:numel(adm)                                   % marker key for the operating points
    h(end+1) = plot(ax1, NaN, NaN, marks{a}, 'MarkerSize', 9, 'MarkerFaceColor', C.muted, 'MarkerEdgeColor', C.ink1); %#ok<AGROW>
    lab(end+1) = "operating point with " + P.catalog(adm(a)).name;                                                   %#ok<AGROW>
end
lg = legend(ax1, h, lab, 'Box', 'off', 'NumColumns', 3, 'Interpreter', 'none');
lg.Layout.Tile = 'south';  lg.TextColor = C.ink2;  lg.FontSize = 9;
out = P.catalog(~[P.catalog.admissible]);
title(tl, sprintf('Pump selection: pump curves vs. loop system curves at the 1200 RPM load (%.1f W per device), %s', ...
    P.q, O.route), 'Color', C.ink1, 'FontWeight', 'bold');
subtitle(tl, {['System curve = cold plate (this model) + rest of the loop \DeltaP_{loop,ref}(V/10 L/min)^2 [A]; ', ...
    'TSC, per-device clamping, best admissible TIM.'], ...
    'Pump curves: data-sheet full-speed curves, digitized and fitted (quadratic, drawn on the data range only).', ...
    char("Not drawn (spec admissibility filter): " + strjoin([out.name] + " (" + [out.why] + ")", ", ") + ".")}, ...
    'Color', C.ink2);
end

function fig = plotPumpOverlayReport(P, S, C)
% Report copy of Figure 15: one panel at the worst-case rest of the loop (S.final.loopRef), with the
% chosen design's system curve, the admissible pumps at full speed and the chosen operating point
% (S.final.pump). The other designs and loop cases are dropped.
O = P.overlay;
i  = find(O.designs == S.final.design, 1);
l  = find(S.pump.loopRef == S.final.loopRef, 1);
adm = find([P.catalog.admissible]);
styles = {'-', '--', ':', '-.'};
col = C.cat(2, :);                                      % the copper color of the report's Figure 7
fig = figure('Color', C.surface, 'Position', [60 60 1150 660]);
ax = axes(fig);  styleAxes(ax, C);  hold(ax, 'on');  ax.XGrid = 'on';  ax.YGrid = 'on';
h = gobjects(0);  lab = strings(0);
if ~isempty(i) && ~isempty(l)
    h(end+1) = plot(ax, O.V_Lmin, O.dPsys_kPa{i}(l, :), '-', 'Color', col, 'LineWidth', 2);
    lab(end+1) = "System: cold plate + rest of the loop";
end
for a = 1:numel(adm)
    pc = P.catalog(adm(a));  f = pc.fit;
    Vk = linspace(f.Qmin, f.Qmax, 200);
    h(end+1) = plot(ax, Vk*60000, pumpCurve(f, Vk)/1e3, styles{a}, 'Color', C.ink1, 'LineWidth', 2.25);   %#ok<AGROW>
    lab(end+1) = pc.name + " at full speed";                                                          %#ok<AGROW>
end
t = P.ops(P.ops.route == O.route & P.ops.design == S.final.design & P.ops.pump == S.final.pump & ...
    P.ops.dPloop_ref_kPa == S.final.loopRef/1e3, :);
if height(t) == 1 && ~isnan(t.Vdot_Lmin)
    plot(ax, t.Vdot_Lmin, t.dP_kPa, 'o', 'MarkerSize', 10, 'MarkerFaceColor', col, 'MarkerEdgeColor', C.ink1, 'LineWidth', 1);
    text(ax, t.Vdot_Lmin + 1.5, t.dP_kPa + 4, sprintf('operating point: %.1f L/min', t.Vdot_Lmin), ...
        'Color', C.ink1, 'FontSize', 9);
end
set(ax, 'XLim', [0 60], 'YLim', [0 110]);
xlabel(ax, 'Coolant flow  [L/min]', 'Color', C.ink2);
ylabel(ax, 'Pressure rise / loss  [kPa]', 'Color', C.ink2);
lg = legend(ax, h, lab, 'Location', 'northeast', 'Box', 'off', 'Interpreter', 'none');
lg.TextColor = C.ink2;  lg.FontSize = 9;
title(ax, 'Pump and system curves', 'Color', C.ink1);
end


%% ===========================================================================
%  Final design (Sec. 3c): handoff to the rest of the thermal stack (deliverables.tex)
%  ===========================================================================

function F = finalDesign(S, Pump, ops, cfgs, rows)
% The chosen plate (S.final) at its full-speed pump operating point, with the as-built base thickness
% (the optimizer's t_b rounded to S.final.tbStep). F.table (long format) holds the geometry, the coolant
% state and the resistance breakdown of the hottest device; F.devices holds every device. R_1D =
% t_b/(k A_p), the base's 1D conduction on the plate area per device, is the value handed to the rest of
% the thermal stack; R_sp, R_conv and R_cal are this model's reference values. error() on a failed check.
fs = S.final;  L = 1/60000;
q  = ops.qDev(S.opt.iOp);
i  = find([Pump.designs.route] == fs.route & [Pump.designs.design] == fs.design, 1);
k  = find([Pump.catalog.name] == fs.pump, 1);
if isempty(i) || isempty(k)
    error('coldPlateStudy:final', 'Design "%s" on "%s" or pump %s is not in the pump step.', ...
        fs.design, fs.route, fs.pump);
end
Di = Pump.designs(i);  pc = Pump.catalog(k);  up = Di.up;
if ~pc.admissible, error('coldPlateStudy:final', 'Pump %s is not admissible (%s).', pc.name, pc.why); end
p  = Di.p;  p.q = q;                         % p.q sets only the model's own outlet and bulk temperatures
d  = Di.d;  tbOpt = d.tb;
d.tb = round(tbOpt/fs.tbStep)*fs.tbStep;     % as built
op = operatingPoint(pc.fit, 1, @(V) systemCurve(p, d, fs.loopRef, S.pump.Vref, V));
if op.flag ~= "ok", error('coldPlateStudy:final', 'No operating point for the final design (%s).', op.flag); end
p.Vdot = op.V;
[rec, r] = designRecord(p, d, up, q, Di.info);
[~, kB] = upstreamResistance(Di.p, cfgs, rows, find(cfgs.short == "TSC clamped"));   % TIM row behind up.Rtim

% Checks: the pump step's operating point is reproduced, and the breakdown adds up
t = Pump.ops(Pump.ops.route == fs.route & Pump.ops.design == fs.design & Pump.ops.pump == fs.pump & ...
    Pump.ops.dPloop_ref_kPa == fs.loopRef/1e3, :);
if height(t) ~= 1, error('coldPlateStudy:final', 'The pump step has no single row for the final design.'); end
lay  = p.layout;
Ap   = p.Wcp*p.L/p.Ndev;                     % plate area per device [m^2]
Rsum = up.Rjc + up.Rpcb + up.Rtim + r.R1D + r.Rsp + r.Rconv + r.Rcal;
fprintf('\n=== Final design (S.final): %s, %s, %s at full speed, rest of the loop %g kPa at %g L/min ===\n', ...
    fs.route, fs.design, fs.pump, fs.loopRef/1e3, S.pump.Vref/L);
ok = checkLine('operating flow = pump-step value (dP does not depend on t_b)', abs(op.V/L/t.Vdot_Lmin - 1), 1e-9);
ok = checkLine(sprintf('T_j change, as-built base %.1f mm vs. optimized %.3f mm [K]', d.tb*1e3, tbOpt*1e3), ...
    abs(rec.Tj_C - t.Tj_C), 0.01) && ok;
ok = checkLine('R_1D = t_b/(k W L/N_dev) by hand', abs(r.R1D/(d.tb/(p.kcp*Ap)) - 1), 1e-12) && ok;
ok = checkLine('R_jc + R_TIM + R_1D + R_sp + R_conv + R_cal = R_eff', abs(Rsum/rec.Reff - 1), 1e-9) && ok;
if ~ok, error('coldPlateStudy:final', 'A final-design check failed (see above).'); end

% Every device: tab centroid (from the plate corner at the inlet), tab size (as in spreadingFactors), terms
if lay.longAlongY, tabX = p.tab(2);  tabY = p.tab(1); else, tabX = p.tab(1);  tabY = p.tab(2); end
iHot  = r.iHot;  n = numel(lay.x);
mdot  = p.rho*op.V;
Tout  = p.Tin + p.Ndev*q/(mdot*p.cp);
TjDev = p.Tin + q*(up.Rjc + up.Rpcb + up.Rtim + r.devRrest);
F.devices = table((1:n)', lay.row, lay.col, lay.x*1e3, lay.y*1e3, repmat(tabX*1e3, n, 1), ...
    repmat(tabY*1e3, n, 1), repmat(r.R1D, n, 1), r.devTheta - r.R1D - r.Rconv, repmat(r.Rconv, n, 1), ...
    r.devRcal, TjDev, (1:n)' == iHot, 'VariableNames', {'device', 'row', 'column', 'x_mm', 'y_mm', ...
    'tab_x_mm', 'tab_y_mm', 'R1D', 'Rsp', 'Rconv', 'Rcal', 'Tj_C', 'hottest'});

% Whole cluster as one block (the rest-of-stack model): the six devices share one mean junction
% temperature and carry the total heat N q. Each term keeps the area its heat crosses: R_jc and R_TIM
% are the N devices in parallel (the TIM on the N tabs, not the cluster outline); the base and the
% channels use the whole plate. A mean pairs with the plate-mean h_eff and the mean coolant temperature.
N      = p.Ndev;  Aplate = p.Wcp*p.L;
iLow   = find(ops.rpm == min(ops.rpm), 1);              % the overload point (200 RPM)
Qcl    = N*[q, ops.qDev(iLow)];                         % total heat: design load, overload [W]
fb     = finEfficiency(p, r, r.hbar);                   % fins at the plate-mean wall h
thB    = mcyEval(p.mcy, d.tb, p.kcp, fb.heff);          % each tab at 1 W, plate-mean h_eff [K/W]
cl.Rjc   = up.Rjc/N;
cl.Rpcb  = up.Rpcb/N;
cl.Rtim  = up.Rtim/N;
cl.R1D   = d.tb/(p.kcp*Aplate);                         % handoff value
cl.Rconv = 1/(fb.heff*Aplate);
cl.Rsp   = mean(thB - N*cl.R1D - N*cl.Rconv)/N;         % mean spreading of the N tabs, in parallel
sp       = spreadingLee(fb.heff, p.kcp, sqrt(p.Acase/pi), sqrt(Ap/pi), d.tb);
cl.RspLee = sp.Rsp/N;                                   % cross-check: one tab in its 1/N of the plate
cl.Rcal  = 1/(2*mdot*p.cp);                             % mean coolant temperature over the plate
cl.R     = cl.Rjc + cl.Rpcb + cl.Rtim + cl.Rsp + cl.R1D + cl.Rconv + cl.Rcal;
cl.TjMean = p.Tin + Qcl*cl.R;                           % [design load, overload] [C]
lumpDev  = (up.Rjc + up.Rpcb + up.Rtim + mean(r.devTheta) + mean(r.devRcal))/N;   % per-device terms, lumped
ok = checkLine('R_1D,plate x N_dev = per-device R_1D', abs(N*cl.R1D/r.R1D - 1), 1e-12);
ok = checkLine('mean coolant rise: mean of the devices = 1/(2 mdot c_p)', abs(mean(r.devRcal)/N/cl.Rcal - 1), 1e-12) && ok;
ok = checkLine('lumped per-device terms reproduce the mean of the six T_j [K]', ...
    abs(p.Tin + Qcl(1)*lumpDev - mean(TjDev)), 1e-9) && ok;
if ~ok, error('coldPlateStudy:final', 'A whole-cluster check failed (see above).'); end
fprintf('  Spreading, whole cluster: six-tab series %.4f K/W; Lee, one tab in its 1/%d of the plate %.4f K/W (ratio %.2f)\n', ...
    cl.Rsp, N, cl.RspLee, cl.RspLee/cl.Rsp);

% Hottest device: geometry, coolant state and resistance breakdown (x across the flow, y along it)
C = { ...  % group, quantity, symbol, value, unit, note
    "design",     "coolant route",                    "-",          fs.route,                 "-",        "one straight pass; inlet edge at y = 0"
    "design",     "optimizer design",                 "-",          fs.design,                "-",        "results/routes.csv"
    "design",     "pump",                             "-",          fs.pump,                  "-",        sprintf("full speed; rest of the loop %g kPa at %g L/min", fs.loopRef/1e3, S.pump.Vref/L)
    "plate",      "material",                         "-",          Di.material,              "-",        ""
    "plate",      "thermal conductivity",             "k",          p.kcp,                    "W/m-K",    ""
    "plate",      "width across the flow",            "W",          p.Wcp*1e3,                "mm",       "x; the 2 x 3 cluster plus 10 mm on every side"
    "plate",      "length along the flow",            "L",          p.L*1e3,                  "mm",       "y; also the channel length"
    "plate",      "base thickness (as built)",        "t_b",        d.tb*1e3,                 "mm",       sprintf("TIM face to channel floor; optimizer %.3f mm", tbOpt*1e3)
    "plate",      "channel depth = fin height",       "H",          d.H*1e3,                  "mm",       ""
    "plate",      "base + fins",                      "t_b + H",    (d.tb + d.H)*1e3,         "mm",       "cover not included (adiabatic, not in the heat path)"
    "plate",      "channel count",                    "N_ch",       d.N,                      "-",        "all in parallel"
    "plate",      "channel width",                    "w",          d.w*1e3,                  "mm",       ""
    "plate",      "wall (fin) thickness",             "t_w",        r.tw*1e3,                 "mm",       ""
    "plate",      "channel pitch",                    "w + t_w",    r.pitch*1e3,              "mm",       ""
    "plate",      "hydraulic diameter",               "D_h",        r.Dh*1e3,                 "mm",       "2 w H/(w + H)"
    "plate",      "depth/width",                      "H/w",        d.H/d.w,                  "-",        ""
    "plate",      "plate area per device",            "A_p",        Ap*1e6,                   "mm^2",     "W L/N_dev; basis of R_1D and R_conv"
    "devices",    "package",                          "-",          p.part,                   "-",        "top-side cooled; drain tab faces the TIM"
    "devices",    "number of devices",                "N_dev",      p.Ndev,                   "-",        sprintf("%d rows along the flow, %d devices per row", lay.nRows, lay.nCols)
    "devices",    "package outline across the flow",  "-",          lay.outX*1e3,             "mm",       ""
    "devices",    "package outline along the flow",   "-",          lay.outY*1e3,             "mm",       ""
    "devices",    "cooling tab across the flow",      "-",          tabX*1e3,                 "mm",       "heat source, uniform flux"
    "devices",    "cooling tab along the flow",       "-",          tabY*1e3,                 "mm",       ""
    "devices",    "tab area = TIM area",              "A_tab",      p.Acase*1e6,              "mm^2",     ""
    "devices",    "hottest device",                   "-",          iHot,                     "-",        sprintf("row %d, column %d; positions in final_design_devices.csv", lay.row(iHot), lay.col(iHot))
    "TIM",        "product",                          "-",          rows.label(kB),           "-",        "also the electrical insulation (polyimide film)"
    "TIM",        "area-specific resistance",         "R''",        rows.Rpp(kB)*1e4,         "K-cm^2/W", "measured impedance, interfaces included"
    "coolant",    "fluid",                            "-",          "50/50 water-ethylene glycol", "-",   "properties at 70 C, held constant"
    "coolant",    "inlet temperature",                "T_in",       p.Tin,                    "C",        ""
    "coolant",    "density",                          "rho",        p.rho,                    "kg/m^3",   ""
    "coolant",    "thermal conductivity",             "k_f",        p.kf,                     "W/m-K",    ""
    "coolant",    "specific heat",                    "c_p",        p.cp,                     "J/kg-K",   ""
    "coolant",    "dynamic viscosity",                "mu",         p.mu*1e3,                 "mPa-s",    ""
    "coolant",    "Prandtl number",                   "Pr",         r.Pr,                     "-",        ""
    "flow",       "total flow",                       "V",          op.V/L,                   "L/min",    "where the pump curve meets the loop curve"
    "flow",       "flow per channel",                 "V/N_ch",     op.V/L/d.N,               "L/min",    "even split over the channels"
    "flow",       "mass flow",                        "mdot",       mdot,                     "kg/s",     ""
    "flow",       "mean channel velocity",            "u",          r.u,                      "m/s",      ""
    "flow",       "Reynolds number",                  "Re",         r.Re,                     "-",        regimeName(r.regimeCode)
    "flow",       "Graetz number",                    "Gz",         r.Gz,                     "-",        "D_h Re Pr/L"
    "flow",       "cold plate pressure drop",         "dP_cp",      r.dP/1e3,                 "kPa",      "friction + K(inf) + K_minor"
    "flow",       "pump pressure rise",               "dP_pump",    op.dP/1e3,                "kPa",      "cold plate + rest of the loop"
    "flow",       "coolant outlet",                   "T_out",      Tout,                     "C",        ""
    "convection", "wall h at the hottest device",     "h",          r.hN,                     "W/m^2-K",  "laminar, developing (Leveque), position factor"
    "convection", "plate-mean wall h",                "h_mean",     r.hbar,                   "W/m^2-K",  ""
    "convection", "fin efficiency",                   "eta_f",      r.etaF,                   "-",        "walls as fins, adiabatic tip at the cover"
    "convection", "effective h on the footprint",     "h_eff",      r.heff,                   "W/m^2-K",  "h (w + 2 eta_f H)/(w + t_w)"
    "resistance", "junction to case",                 "R_jc",       up.Rjc,                   "K/W",      "data sheet"
    "resistance", "TIM",                              "R_TIM",      up.Rtim,                  "K/W",      "R''/A_tab"
    "resistance", "base, 1D conduction, per device",  "R_1D",       r.R1D,                    "K/W",      "t_b/(k A_p); the per-device share of R_1D,plate"
    "resistance", "base, spreading (reference)",      "R_sp",       r.Rsp,                    "K/W",      "relative to A_p; rectangular series with all six tabs (Muzychka et al. 2003)"
    "resistance", "convection (reference)",           "R_conv",     r.Rconv,                  "K/W",      "1/(h_eff A_p)"
    "resistance", "coolant rise (reference)",         "R_cal",      r.Rcal,                   "K/W",      sprintf("%g/(mdot c_p): devices upstream plus half of the own row", lay.calFactor(iHot))
    "resistance", "cold plate",                       "R_cp",       r.Rrest,                  "K/W",      "R_1D + R_sp + R_conv + R_cal"
    "resistance", "TIM + cold plate",                 "-",          (up.Rtim + r.Rrest),      "K/W",      ""
    "resistance", "junction to coolant inlet",        "R_eff",      rec.Reff,                 "K/W",      "hottest device"
    "result",     "heat per device",                  "q",          q,                        "W",        sprintf("%s, steady state", ops.name(S.opt.iOp))
    "result",     "junction temperature",             "T_j",        rec.Tj_C,                 "C",        sprintf("hottest device; T_j,max = %g C", p.Tjmax)
    "cluster",    "devices lumped into one block",    "N",          N,                        "-",        "one mean junction temperature for the cluster"
    "cluster",    "total heat, design load",          "Q",          Qcl(1),                   "W",        ops.name(S.opt.iOp)
    "cluster",    "total heat, overload",             "Q_200",      Qcl(2),                   "W",        ops.name(iLow)
    "cluster",    "heat-source and TIM area",         "N A_tab",    N*p.Acase*1e6,            "mm^2",     "the six tabs; the 55 x 47 mm cluster outline is not a heat path"
    "cluster",    "plate area",                       "W L",        Aplate*1e6,               "mm^2",     "basis of R_1D,plate and R_conv,plate"
    "cluster",    "cell per device for spreading",    "A_p",        Ap*1e6,                   "mm^2",     sprintf("%.1f x %.1f mm, one tab per cell", p.Wcp/lay.nCols*1e3, p.L/lay.nRows*1e3)
    "cluster",    "fin efficiency, plate mean",       "eta_f,mean", fb.etaF,                  "-",        "at the plate-mean wall h"
    "cluster",    "effective h, plate mean",          "h_eff,mean", fb.heff,                  "W/m^2-K",  "h_mean (w + 2 eta_f H)/(w + t_w)"
    "cluster",    "junction to case",                 "R_jc/N",     cl.Rjc,                   "K/W",      "six devices in parallel"
    "cluster",    "TIM",                              "R_TIM/N",    cl.Rtim,                  "K/W",      "R''/(N A_tab)"
    "cluster",    "base, spreading (reference)",      "R_sp,cl",    cl.Rsp,                   "K/W",      "six-tab series at h_eff,mean: mean of the tabs / N"
    "cluster",    "base, spreading (Lee cross-check)", "R_sp,Lee",  cl.RspLee,                "K/W",      "one tab in its cell (Lee et al. 1995), centre value / N"
    "cluster",    "base, 1D conduction (handoff)",    "R_1D,plate", cl.R1D,                   "K/W",      "t_b/(k W L); carries the total heat; does not depend on the flow"
    "cluster",    "convection (reference)",           "R_conv,plate", cl.Rconv,               "K/W",      "1/(h_eff,mean W L)"
    "cluster",    "coolant rise, mean (reference)",   "R_cal,mean", cl.Rcal,                  "K/W",      "1/(2 mdot c_p): mean coolant temperature over the plate"
    "cluster",    "junction to coolant inlet",        "R_cl",       cl.R,                     "K/W",      "sum of the cluster terms; T_j,mean = T_in + Q R_cl"
    "cluster",    "mean junction temperature",        "T_j,mean",   cl.TjMean(1),             "C",        sprintf("design load; hottest device %.2f C (per-device model)", rec.Tj_C)
    "cluster",    "mean junction temperature, overload", "T_j,mean,200", cl.TjMean(2),       "C",        "as if steady"
    };
val = strings(size(C, 1), 1);
for j = 1:size(C, 1)
    v = C{j, 4};
    if isnumeric(v) || islogical(v), val(j) = string(sprintf('%.6g', v)); else, val(j) = string(v); end
end
F.table = table(string(C(:, 1)), string(C(:, 2)), string(C(:, 3)), val, string(C(:, 5)), string(C(:, 6)), ...
    'VariableNames', {'group', 'quantity', 'symbol', 'value', 'unit', 'note'});
F.summary = struct('route', fs.route, 'design', fs.design, 'pump', fs.pump, 'loopRef_kPa', fs.loopRef/1e3, ...
    'material', Di.material, 'k', p.kcp, 'W_mm', p.Wcp*1e3, 'L_mm', p.L*1e3, 'tb_mm', d.tb*1e3, ...
    'tbOpt_mm', tbOpt*1e3, 'N', d.N, 'w_mm', d.w*1e3, 'H_mm', d.H*1e3, 'tw_mm', r.tw*1e3, 'Ap_mm2', Ap*1e6, ...
    'Vdot_Lmin', op.V/L, 'u_m_s', r.u, 'Re', r.Re, 'regime', regimeName(r.regimeCode), 'dPcp_kPa', r.dP/1e3, ...
    'Tout_C', Tout, 'iHot', iHot, 'q', q, 'Rjc', up.Rjc, 'Rtim', up.Rtim, 'R1D', r.R1D, 'Rsp', r.Rsp, ...
    'Rconv', r.Rconv, 'Rcal', r.Rcal, 'Rcp', r.Rrest, 'Reff', rec.Reff, 'Tj_C', rec.Tj_C, ...
    'Ncl', N, 'Qcl', Qcl(1), 'Qcl200', Qcl(2), 'R1Dplate', cl.R1D, 'RjcCl', cl.Rjc, 'RtimCl', cl.Rtim, ...
    'RspCl', cl.Rsp, 'RspLee', cl.RspLee, 'RconvCl', cl.Rconv, 'RcalCl', cl.Rcal, 'Rcl', cl.R, ...
    'TjMean', cl.TjMean(1), 'TjMean200', cl.TjMean(2), 'heffMean', fb.heff, 'etaMean', fb.etaF);
end

function printFinalDesign(F)
% Console summary of the final design (Sec. 3c).
s = F.summary;
fprintf('  Plate: %s, %.0f x %.0f mm; base %.1f mm as built (optimizer %.3f mm); %d channels %.2f x %.1f mm, walls %.2f mm\n', ...
    s.material, s.W_mm, s.L_mm, s.tb_mm, s.tbOpt_mm, s.N, s.w_mm, s.H_mm, s.tw_mm);
fprintf('  Flow: %.2f L/min (%.3f L/min per channel), u = %.2f m/s, Re = %.0f (%s), dP_cp = %.2f kPa, T_out = %.2f C\n', ...
    s.Vdot_Lmin, s.Vdot_Lmin/s.N, s.u_m_s, s.Re, s.regime, s.dPcp_kPa, s.Tout_C);
fprintf('  Base, 1D conduction (handoff): R_1D,plate = t_b/(k W L) = %.1f mm/(%g W/m-K x %.0f x %.0f mm) = %.5f K/W (%.4f K/W per device)\n', ...
    s.tb_mm, s.k, s.W_mm, s.L_mm, s.R1Dplate, s.R1D);
fprintf('  Hottest device %d: R_jc %.3f + R_TIM %.3f + R_1D %.4f + R_sp %.4f + R_conv %.4f + R_cal %.4f = R_eff %.4f K/W\n', ...
    s.iHot, s.Rjc, s.Rtim, s.R1D, s.Rsp, s.Rconv, s.Rcal, s.Reff);
fprintf('  T_j = %.2f C at %.1f W per device; TIM + cold plate %.4f K/W (cold plate %.4f K/W)\n', ...
    s.Tj_C, s.q, s.Rtim + s.Rcp, s.Rcp);
fprintf(['  Whole cluster as one block (%d devices, h_eff,mean %.0f W/m^2-K): R_jc/N %.4f + R_TIM/N %.4f + R_sp %.4f\n' ...
         '    + R_1D,plate %.5f + R_conv %.5f + R_cal,mean %.5f = %.4f K/W -> mean T_j %.2f C at %.0f W (%.1f C at %.0f W)\n'], ...
    s.Ncl, s.heffMean, s.RjcCl, s.RtimCl, s.RspCl, s.R1Dplate, s.RconvCl, s.RcalCl, s.Rcl, s.TjMean, s.Qcl, ...
    s.TjMean200, s.Qcl200);
end
