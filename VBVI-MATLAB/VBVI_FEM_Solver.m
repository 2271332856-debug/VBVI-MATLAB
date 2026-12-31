function [time, voltage] = VBVI_FEM_Solver(p, nElements)
%VBVI_FEM_SOLVER  Sprung vehicle on a simply supported piezoelectric beam.
%   [time, voltage] = VBVI_FEM_Solver(p, nElements) returns rows in seconds
%   and volts. See main.m for parameters. The road profile is flat.
%   The original call VBVI_FEM_Solver(nElements, p) is also accepted.

    if isnumeric(p) && isstruct(nElements)
        [p, nElements] = deal(nElements, p);
    end
    validateattributes(nElements, {'numeric'}, ...
        {'scalar','integer','positive','finite'}, mfilename, 'nElements');

    dt = p.dt;
    time = (0:p.N_time)*dt;
    voltage = zeros(size(time));
    le = p.L/nElements;

    % Each node has a transverse displacement and a rotation. A zero
    % denotes a constrained displacement at one of the two end supports.
    dofs = zeros(nElements+1, 2);
    dofs(:,2) = [1:2:2*nElements-1, 2*nElements].';
    dofs(2:end-1,1) = (2:2:2*nElements-2).';
    vehicle = 2*nElements + 1;
    electric = vehicle + 1;
    n = electric;

    % Consistent Euler-Bernoulli mass, stiffness and Rayleigh damping.
    Me = p.m*le/420 * ...
        [156,      22*le,     54,       -13*le;
         22*le,    4*le^2,    13*le,    -3*le^2;
         54,       13*le,     156,      -22*le;
        -13*le,   -3*le^2,   -22*le,     4*le^2];
    Ke = 2*p.EI/le^3 * ...
        [6,        3*le,     -6,         3*le;
         3*le,     2*le^2,   -3*le,      le^2;
        -6,       -3*le,      6,        -3*le;
         3*le,     le^2,     -3*le,      2*le^2];
    De = p.a0*Me + p.a1*Ke;

    M0 = sparse(n,n);
    K0 = sparse(n,n);
    C0 = sparse(n,n);
    for e = 1:nElements
        location = [dofs(e,:), dofs(e+1,:)];
        free = location > 0;
        id = location(free);
        M0(id,id) = M0(id,id) + Me(free,free);
        K0(id,id) = K0(id,id) + Ke(free,free);
        C0(id,id) = C0(id,id) + De(free,free);

        % Integrate the curvature only over the part covered by the patch.
        % Its end points may lie between nodes.
        left = (e-1)*le;
        xa = max(0, p.Lp1-left);
        xb = min(le, p.Lp2-left);
        if xb > xa + 1e-10
            coupling = p.theta*(slope(xb,le) - slope(xa,le));
            K0(id,electric) = K0(id,electric) + coupling(free);
            M0(electric,id) = M0(electric,id) - coupling(free).';
        end
    end

    % All covered elements share one voltage DOF and one external resistor.
    M0(electric,electric) = p.Ce;
    C0(electric,electric) = 1/p.R;
    M0(vehicle,vehicle) = p.mv;
    K0(vehicle,vehicle) = p.kv;
    C0(vehicle,vehicle) = p.cv;

    u = zeros(n,1);
    velocity = zeros(n,1);
    acceleration = zeros(n,1);
    previousLoad = zeros(n,1);
    for step = 1:p.N_time
        x = p.v*time(step+1);
        M = M0;
        C = C0;
        K = K0;
        F = zeros(n,1);

        if x >= 0 && x < p.L
            e = min(floor(x/le)+1, nElements);
            xi = x - (e-1)*le;
            r = xi/le;
            N = [1-3*r^2+2*r^3; xi*(1-r)^2; 3*r^2-2*r^3; xi^2/le*(r-1)];
            Nx = slope(xi,le);
            Nxx = [(-6+12*r)/le^2; (-4+6*r)/le; ...
                    (6-12*r)/le^2; (-2+6*r)/le];

            location = [dofs(e,:), dofs(e+1,:)];
            free = location > 0;
            id = location(free);
            N = N(free);
            Nx = Nx(free);
            Nxx = Nxx(free);

            % Moving-contact contributions, including the convective terms.
            M(id,id) = M(id,id) + p.mw*(N*N.');
            C(id,id) = C(id,id) + 2*p.v*p.mw*(N*Nx.') + p.cv*(N*N.');
            K(id,id) = K(id,id) + p.v^2*p.mw*(N*Nxx.') ...
                     + p.v*p.cv*(N*Nx.') + p.kv*(N*N.');
            K(vehicle,id) = -p.v*p.cv*Nx.' - p.kv*N.';
            K(id,vehicle) = -p.kv*N;
            C(vehicle,id) = -p.cv*N.';
            C(id,vehicle) = -p.cv*N;
            F(id) = -(p.mv+p.mw)*p.g*N;
        end

        % Incremental Newmark update from the supplied solver (beta=1/4,
        % gamma=1/2). Evaluate equilibrium with the current contact matrices.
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

function dN = slope(x,le)
% First spatial derivatives of the four cubic Hermite shape functions.
    dN = [-6*x/le^2 + 6*x^2/le^3;
           1 - 4*x/le + 3*(x/le)^2;
           6*x/le^2 - 6*x^2/le^3;
          -2*x/le + 3*(x/le)^2];
end
