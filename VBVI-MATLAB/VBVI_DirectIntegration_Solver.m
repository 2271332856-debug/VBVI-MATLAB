function [time, voltage] = VBVI_DirectIntegration_Solver(p)
%VBVI_DIRECTINTEGRATION_SOLVER  Integrate the first-mode moving-load model.
%   [time, voltage] = VBVI_DirectIntegration_Solver(p) returns rows in
%   seconds and volts. See main.m for the parameters and time grid.
%   The state is [modal displacement; modal velocity; patch voltage].
%   ode45 integrates the coupled equations independently of the closed form.

    time = (0:p.N_time)*p.dt;
    options = odeset('RelTol',1e-11, 'AbsTol',1e-13, 'MaxStep',p.dt/2);
    [~, state] = ode45(@(t,y) firstModeRhs(t,y,p), time(:), zeros(3,1), options);
    voltage = state(:,3).';
end

function dy = firstModeRhs(t, y, p)
    q = y(1);
    qDot = y(2);
    V = y(3);
    qDDot = p.S*sin(p.omegaD*t) - p.omega1^2*q - p.chi*V;
    VDot = (p.M1*p.chi*qDot - V/p.R)/p.Ce;
    dy = [qDot; qDDot; VDot];
end
