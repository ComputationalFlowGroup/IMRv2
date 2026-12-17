% Test fixed-temperature equilibrium water vapor with radial models 5/6.
%
% Run from the repository root: imr_setup; s_test_water_equilibrium_phase
% Two figures are saved to examples/, one per quantity.
%
% The option is generic: it needs no fluid-specific code path, and this
% file demonstrates that on the package's default profile.
%
% The vapor is assumed spatially uniform and saturated at the prescribed
% wall temperature. Its mass therefore follows m_v/m_v(0) = (R/R0)^3.
% This reduced model does not resolve latent heat, vapor diffusion, or
% interfacial kinetics. kappa=1 makes the noncondensable gas isothermal.

profile = @imr.fluids.water;
temperature = 298.15; % K
pressure = 101325;    % Pa
R0 = 50e-6;
Req = 40e-6;
% Water's collapse scale R0*sqrt(rho/p_inf) is 5.12 us here, so the 30 us
% window spans 5.9 of them: long enough for several oscillations.
times = linspace(0,30e-6,601);

% Transport comes from the profile itself rather than being restated, so the
% pressure arithmetic below cannot drift from the values the solver used.
water = imr.fluids.water();
sigma = water.transport.surft;
mu = water.transport.mu;

[args,ref] = imr.nondimensionalize('fluid',profile,'t8',temperature, ...
    'p8',pressure,'r0',R0,'req',Req,'mu',mu,'surft',sigma, ...
    'g',0,'stress',1,'lambda1',0,'lambda2',0,'kappa',1, ...
    'vapor',1,'bubtherm',0,'medtherm',0,'masstrans',0, ...
    'equilibrium_phase',1,'hugoniot_s',1.65,'nstate',7.15, ...
    'tvector',times,'method',23,'reltol',1e-9,'abstol',1e-10);
% hugoniot_s = 1.65 and nstate = 7.15 are the package defaults, restated
% here only to make the Mie-Gruneisen settings of radial 5/6 explicit.

% Invalid combinations must fail during preparation.
invalid_options = {{'kappa',1.4}, {'radial',2}, {'vapor',0}};
for j = 1:numel(invalid_options)
    rejected = false;
    try
        imr.configuration.prepare_case('nodal',args{:},'radial',5,invalid_options{j}{:});
    catch err
        assert(contains(err.message,'equilibrium_phase'), 'Unexpected input error.');
        rejected = true;
    end
    assert(rejected, 'An incompatible equilibrium-phase option was accepted.');
end
assert(all(imr.physics.equilibrium_vapor_fraction([0.5 1 2],0,1,1,1) == 1), ...
    'The pure-vapor limiting mass fraction is incorrect.');

saturation = imr.fluid_properties(profile,[],temperature);
pv = saturation.pressure/ref.P8;
assert(pv > 0, 'equilibrium_phase needs a positive saturation pressure.');
gas_pressure_initial = (1 + 2*sigma/(pressure*Req) - pv)*(Req/R0)^3;
radial_models = [5 6];
solvers = {@imr.solve_nodal,@imr.solve_spectral};
solver_names = {'nodal','spectral'};
radius = cell(numel(radial_models),numel(solvers));
phase_mass_ratio = cell(size(radius));

for j = 1:numel(radial_models)
    for k = 1:numel(solvers)
        [t,R,~,P,~,~,kv,used] = solvers{k}(args{:},'radial',radial_models(j));
        assert(numel(t) == numel(times) && abs(t(end)*ref.t0-times(end)) < 1e-12, ...
            'The solver did not reach the requested final time.');
        assert(all(isfinite(R)) && all(isfinite(P)) && all(isfinite(kv)), ...
            'The solver returned nonfinite values.');
        assert(isequal(size(kv),size(R)) && all(kv > 0 & kv < 1), ...
            'The equilibrium vapor mass fraction is invalid.');
        assert(used.equilibrium_phase == 1, 'The input record lost the option.');
        expected_pressure = gas_pressure_initial*R.^(-3) + pv;
        assert(max(abs(P-expected_pressure)) < 1e-5, ...
            'The pressure does not follow the prescribed equilibrium law.');
        mass_ratio = (kv./(1-kv))/(kv(1)/(1-kv(1)));
        assert(max(abs(mass_ratio-R.^3)) < 1e-10, ...
            'The saturated vapor mass does not follow the bubble volume.');
        assert(max(abs(R-R(1))) > 1e-4, 'The test did not exercise bubble motion.');
        % The existing constant-vapor pressure law gives identical dynamics.
        [t_old,R_old,~,P_old,~,~,kv_old] = solvers{k}(args{:}, ...
            'radial',radial_models(j),'equilibrium_phase',0);
        assert(isempty(kv_old) && max(abs(t_old-t)) < 1e-12 && ...
            max(abs(R_old-R)) < 1e-9 && max(abs(P_old-P)) < 1e-9, ...
            'The option unexpectedly changed the existing pressure dynamics.');
        radius{j,k} = R;
        phase_mass_ratio{j,k} = mass_ratio;
        fprintf('radial %d, %s: pressure and vapor-mass checks passed.\n', ...
            radial_models(j),solver_names{k});
    end
end

% One figure per quantity, not subplots, each curve 3 pt with markers.
out_dir = fileparts(mfilename('fullpath'));
colors  = {[0 0.4470 0.7410],[0.8500 0.3250 0.0980]};
markers = {'o','s'};
quantities = {radius, phase_mass_ratio};
ylabels = {'$R/R_0$','$m_v/m_v(0)$'};
names = {'water_equilibrium_phase_radius','water_equilibrium_phase_mass'};
for q = 1:numel(quantities)
    fig = figure('Name','Water equilibrium phase change','Color','w', ...
        'Position',[100 100 700 600]);
    ax = axes('Parent',fig);
    hold(ax,'on');
    for j = 1:numel(radial_models)
        for k = 1:numel(solvers)
            plot(ax,times*1e6,quantities{q}{j,k}, ...
                'Color',colors{j},'LineWidth',3, ...
                'Marker',markers{k},'MarkerIndices',1:40:numel(times), ...
                'DisplayName',sprintf('radial %d, %s',radial_models(j), ...
                solver_names{k}));
        end
    end
    xlabel(ax,'Time ($\mu$s)','Interpreter','latex');
    ylabel(ax,ylabels{q},'Interpreter','latex');
    legend(ax,'Location','best','Interpreter','latex');
    box(ax,'on');
    exportgraphics(fig,fullfile(out_dir,[names{q} '.png']),'Resolution',200);
end
