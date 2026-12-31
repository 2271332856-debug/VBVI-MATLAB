function [time, voltage] = VBVI_Theory_Solver(p)
%VBVI_THEORY_SOLVER  Closed-form voltage for a first-mode moving load.
%   [time, voltage] = VBVI_Theory_Solver(p) returns rows in seconds and
%   volts over a single crossing. Use the parameter block in main.m.
%   Assumptions: no mechanical damping, a constant moving weight, zero
%   initial conditions and a finite resistive load.

    time = (0:p.N_time)*p.dt;
    M1 = p.M1;
    chi = p.chi;
    S = p.S;
    Ce = p.Ce;
    R = p.R;
    wd = p.omegaD;
    w1 = p.omega1;
    if chi == 0
        voltage = zeros(size(time));
        return
    end

    % chi is mass-normalized. Ce and R are the physical circuit values.
    wA = sqrt(w1^2 + M1*chi^2/Ce);
    tau = R*Ce;

    % Particular solution at the moving-load frequency.
    Dp = (w1^2-wd^2)^2 + (tau*wd)^2*(wA^2-wd^2)^2;
    A = M1*chi*S*Ce*R^2*wd^2*(wA^2-wd^2)/Dp;
    B = M1*chi*S*R*wd*(w1^2-wd^2)/Dp;

    % Cardano form of the characteristic roots:
    % 2*wa-1/tau and -wa +/- i*wb.
    alpha = tau*wA;
    beta = tau*w1;
    radicand = 3*(4*alpha^6-alpha^4-18*alpha^2*beta^2 ...
                    + 27*beta^4+4*beta^2);
    if ~isfinite(radicand) || radicand < 0
        error('VBVI:Cardano', 'The Cardano expression is outside its real-valued range.');
    end
    u = nthroot(36*alpha^2-108*beta^2+12*sqrt(radicand)-8, 3);
    if abs(u) < 1e-14
        error('VBVI:Cardano', 'The Cardano denominator is too close to zero.');
    end
    wa = (1+u/4+(1-3*alpha^2)/u)/(3*tau);
    wb2 = w1^2/(1-2*tau*wa)-wa^2;
    if ~isfinite(wb2) || wb2 <= 0
        error('VBVI:RootPair', 'This expression requires an oscillatory root pair.');
    end
    wb = sqrt(wb2);

    % Homogeneous coefficients enforce the initial conditions.
    Dh = (3*tau*wa-1)^2 + (tau*wb)^2;
    G1 = -tau^2*(2*A*wa*wd + B*(wa^2+wb^2-wd^2))/Dh;
    G2 = (2*A*tau^2*wa*wd + B*((6*tau*wa-1)-tau^2*(8*wa^2+wd^2)))/Dh;
    H3 = tau^2*wa*(6*wa^2-2*wb^2+3*wd^2) ...
         + tau*(wb^2-5*wa^2-wd^2)+wa;
    G3 = -(A*wd*(tau^2*(3*wa^2+wb^2)-4*tau*wa+1) + B*H3)/(Dh*wb);

    voltage = A*sin(wd*time) + B*cos(wd*time) ...
            + G1*exp((2*wa-1/tau)*time) ...
            + exp(-wa*time).*(G2*cos(wb*time) + G3*sin(wb*time));
    voltage(1) = 0;
end
