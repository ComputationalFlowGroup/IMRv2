% Copyright (C) The IMR developers (see README.md)
% SPDX-License-Identifier: GPL-3.0-or-later

% Vapor mass fraction for a spatially uniform saturated vapor at fixed
% reference temperature. Radius and pressures are dimensionless. The
% noncondensable gas is isothermal and has fixed mass; the vapor stays at
% the prescribed wall temperature, so its density is fixed and its mass
% grows with the bubble volume. Both mass terms omit the common
% initial-volume factor, which cancels in the fraction.
function kv = equilibrium_vapor_fraction(R,Pg0,Pv,Ra,Rv)
    vapor_mass = (Pv/Rv).*R.^3;
    gas_mass = Pg0/Ra;
    kv = vapor_mass./(gas_mass + vapor_mass);
end
