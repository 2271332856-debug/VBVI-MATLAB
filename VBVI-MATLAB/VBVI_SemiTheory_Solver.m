function [time, voltage] = VBVI_SemiTheory_Solver(p, nModes)
%VBVI_SEMITHEORY_SOLVER  Sine-series solution with a sprung vehicle.
%   [time, voltage] = VBVI_SemiTheory_Solver(p, nModes) returns rows in
%   seconds and volts. See main.m for parameters. The road profile is flat.
%   Coordinates are the bridge modes, vehicle displacement and voltage.

    validateattributes(nModes, {'numeric'}, ...
        {'scalar','integer','positive','finite'}, mfilename, 'nModes');
    if isfield(p,'mw') && p.mw ~= 0
        error('VBVI:ModalMass', 'The modal vehicle model requires mw = 0.');
    end
    dt = p.dt;
    time = (0:p.N_time)*dt;
    voltage = zeros(size(time));

    % Unscaled sine modes have generalized mass m*L/2.
    k = (1:nModes).'*pi/p.L;
    omega = k.^2*sqrt(p.EI/p.m);
    drive = k*p.v;
    mass = p.m*p.L/2;
    theta = p.theta*k.*(cos(k*p.Lp2) - cos(k*p.Lp1));
    modalDamping = p.a0*mass + p.a1*mass*omega.^2;

    b = 1:nModes;
    vehicle = nModes+1;
    electric = nModes+2;
    n = electric;

    % The last row is the differentiated circuit equation
    % Ce*V'' + V'/R - theta.'*q'' = 0.
    M = zeros(n);
    M(b,b) = mass*eye(nModes);
    M(vehicle,vehicle) = p.mv;
    M(electric,b) = -theta.';
    M(electric,electric) = p.Ce;

    C0 = zeros(n);
    C0(b,b) = diag(modalDamping);
    C0(vehicle,vehicle) = p.cv;
    C0(electric,electric) = 1/p.R;
    K0 = zeros(n);
    K0(b,b) = diag(mass*omega.^2);
    K0(vehicle,vehicle) = p.kv;
    K0(b,electric) = theta;

    u = zeros(n,1);
    velocity = zeros(n,1);
    acceleration = zeros(n,1);
    previousLoad = zeros(n,1);
    for step = 1:p.N_time
        t = time(step+1);
        C = C0;
        K = K0;
        F = zeros(n,1);
        if p.v*t >= 0 && p.v*t < p.L
            s = sin(drive*t);
            sDot = drive.*cos(drive*t);
            C(b,b) = C(b,b) + p.cv*(s*s.');
            C(b,vehicle) = -p.cv*s;
            C(vehicle,b) = -p.cv*s.';
            K(b,b) = K(b,b) + p.cv*(s*sDot.') + p.kv*(s*s.');
            K(b,vehicle) = -p.kv*s;
            K(vehicle,b) = -(p.cv*sDot + p.kv*s).';
            F(b) = -p.mv*p.g*s;
        end

        % Same incremental Newmark update as in the finite element solver.
        Keff = K + 2*C/dt + 4*M/dt^2;
        Feff = F-previousLoad + (4*M/dt+2*C)*velocity + 2*M*acceleration;
        du = Keff \ Feff;
        u = u + du;
        velocity = velocity + (2*du/dt - 2*velocity);
        acceleration = M \ (F - C*velocity - K*u);
        previousLoad = F;
        voltage(step+1) = u(electric);
    end
end
