% file s_test_suite_equilibrium_phase.m
% brief checks the fixed-temperature equilibrium vapor mass diagnostic

% Copyright (C) The IMR developers (see README.md)
% SPDX-License-Identifier: GPL-3.0-or-later

% brief equilibrium_phase reports a vapor mass fraction as the seventh
% output of the Mie-Gruneisen models (radial 5 and 6) for a spatially
% uniform saturated vapor held at the reference temperature. It adds a
% diagnostic only: the pressure law and the dynamics are those the
% constant-vapor polytropic case already produces, and this suite pins
% both that equality and the mass law itself. It needs no stored results.
% Run it from tests/ after imr_test_setup.
clear;

% The option is off unless asked for, and the seventh output stays empty.
assert(imr.configuration.defaults().equilibrium_phase == 0);

% Limiting mass fractions of the closed form. With no noncondensable gas
% the bubble is pure vapor at every radius; with no vapor it is pure gas.
R = [0.5 1 2];
assert(all(imr.physics.equilibrium_vapor_fraction(R,0,1,1,1) == 1));
assert(all(imr.physics.equilibrium_vapor_fraction(R,1,0,1,1) == 0));
% Vapor mass scales with volume, gas mass does not, so the mass ratio
% m_v/m_g is proportional to R^3 with the gas constants as its factor.
Pg0 = 0.7; Pv = 0.2; Ra = 0.5; Rv = 0.8;
kv = imr.physics.equilibrium_vapor_fraction(R,Pg0,Pv,Ra,Rv);
ratio = kv./(1-kv);
assert(max(abs(ratio - (Pv/Rv)/(Pg0/Ra)*R.^3)) < 1e-14);
fprintf('Equilibrium vapor mass fraction limits and volume law PASSED.\n');

% Every requirement of the reduced model is enforced before integration.
good = {'radial',5,'vapor',1,'kappa',1,'bubtherm',0,'medtherm',0, ...
    'masstrans',0,'equilibrium_phase',1,'pv',0.2,'req',0.8, ...
    'tvector',linspace(0,0.2,41),'stress',1,'reltol',1e-10, ...
    'abstol',1e-10,'method',ci_safe_method()};
imr.configuration.prepare_case('nodal',good{:});
imr.configuration.prepare_case('nodal',good{:},'radial',6);
% masstrans = 1 needs bubtherm = 1 here, or the earlier masstrans guard
% raises its own message before the equilibrium_phase one.
rejected = {{'radial',1}, {'radial',2}, {'radial',4}, {'kappa',1.4}, ...
    {'vapor',0}, {'bubtherm',1,'radial',2}, ...
    {'masstrans',1,'bubtherm',1,'radial',2}};
for k = 1:numel(rejected)
    f_expect_message(@() imr.configuration.prepare_case('nodal', ...
        good{:},rejected{k}{:}), 'equilibrium_phase');
end
% A zero saturation pressure would make the reported mass identically zero.
f_expect_message(@() imr.configuration.prepare_case('nodal',good{:},'pv',0), ...
    'Pv');
fprintf('Equilibrium phase input requirements PASSED.\n');

% Integration: the diagnostic appears, obeys the volume law, and leaves
% the radius and pressure histories of the existing case untouched.
solvers = {@imr.solve_nodal, @imr.solve_spectral};
names = {'nodal','spectral'};
for radial = [5 6]
    for mode = 1:numel(solvers)
        args = [good, {'radial',radial}];
        [t,radius,~,pressure,~,~,fraction,used] = solvers{mode}(args{:});
        [is_complete, completion_msg] = imrtest.completion_check(t,0.2);
        assert(is_complete, 'radial %d, %s did not complete: %s', ...
            radial, names{mode}, completion_msg);
        assert(used.equilibrium_phase == 1, 'The input record lost the option.');
        assert(isequal(size(fraction),size(radius)));
        assert(all(isfinite(fraction)) && all(fraction > 0 & fraction < 1));
        % Motion is needed, or the volume law below is vacuous.
        assert(max(abs(radius - 1)) > 1e-3, 'The case did not move.');
        mass_ratio = (fraction./(1-fraction))/(fraction(1)/(1-fraction(1)));
        assert(max(abs(mass_ratio - radius.^3)) < 1e-10, ...
            'radial %d, %s: the vapor mass does not follow the volume.', ...
            radial, names{mode});
        % The same run without the option: identical dynamics, no output.
        [t0,radius0,~,pressure0,~,~,fraction0] = ...
            solvers{mode}(args{:},'equilibrium_phase',0);
        assert(isempty(fraction0), 'The seventh output must stay empty.');
        assert(max(abs(t0-t)) < 1e-12 && max(abs(radius0-radius)) < 1e-12 ...
            && max(abs(pressure0-pressure)) < 1e-12, ...
            'radial %d, %s: the diagnostic changed the dynamics.', ...
            radial, names{mode});
        fprintf('Equilibrium phase radial %d, %s PASSED.\n', radial, names{mode});
    end
end

% describe_case keeps its old arity: callers passing 19 inputs still work.
imr.solvers.describe_case(5,0,0,0,0,0,0,0,0.2,100,0,1,0,'nodal',0,0,0,0,0);
fprintf('describe_case backward compatibility PASSED.\n');

fprintf('ALL EQUILIBRIUM PHASE TESTS PASSED.\n');

function f_expect_message(fun,fragment)
    try
        fun();
    catch err
        assert(contains(err.message,fragment), ...
            'Unexpected error: %s', err.message);
        return
    end
    error('Expected an error mentioning %s.', fragment);
end
