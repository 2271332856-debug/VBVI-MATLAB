%% Vehicle-bridge-voltage interaction (VBVI) | Four-method comparison
% Run this script from the project folder. All inputs are in SI units.
% The patch has continuous electrodes. The vehicle crosses a smooth span
% at constant speed. The bridge, vehicle and electrical system start at rest.

%% 1. User inputs
p = struct();
p.R = 50e6;             % Common load resistance [ohm] = 50 megohms
p.L = 25;               % Span [m]
p.m = 4800;             % Bridge mass per unit length [kg/m]
p.E = 27.5e9;           % Bridge Young's modulus [Pa]
p.I = 0.15;             % Second moment of area [m^4]
p.b = 8;                % Bridge width [m]
p.zetaBridge = 0;       % Rayleigh damping ratio at modes 1 and 2

p.mv = 900;             % Sprung mass [kg]
p.mw = 0;               % Set to zero for this four-method comparison [kg]
p.kv = 1.5e6;           % Suspension stiffness [N/m]
p.zetaVehicle = 0;      % Vehicle damping ratio
p.v = 5;                % Vehicle speed [m/s]
p.g = 9.8;              % Gravitational acceleration [m/s^2]

p.Lp = 15;              % P-PEG length [m]
p.xp = p.L/2;           % Patch center from the left support [m]
p.bp = 1;               % Patch width [m]
p.hp = 0.005;           % Patch thickness [m]
p.s11 = 20e-12;         % Elastic compliance [m^2/N]
p.d31 = -280e-12;       % Piezoelectric strain coefficient [C/N]
p.eps33T = 3400*8.854e-12;  % Permittivity at constant stress [F/m]

nModes = 100;           % Sine modes for the semi-theoretical model
nElements = 100;        % Uniform beam elements for the FEM model
targetDt = 1e-3;        % Maximum sampling interval [s]
makePlots = true;       % Set false to run without graphics
saveResults = true;     % Save numerical results and any figures in results/
plotSpectrum = true;    % Also plot the FEM voltage spectrum from 0 to 10 Hz

%% 2. Derived parameters and shared sampling grid
validateattributes(p.R, {'numeric'}, {'real','finite','scalar','positive'});
validateattributes(targetDt, {'numeric'}, {'real','finite','scalar','positive'});
assert(all([p.L,p.m,p.E,p.I,p.b,p.mv,p.kv,p.v,p.g,p.Lp,p.bp,p.hp,p.s11] > 0), ...
    'Lengths, mass, stiffness, speed, gravity and compliance must be positive.');
assert(p.mw == 0, 'Use mw = 0 for the four-method example.');
assert(p.zetaBridge >= 0 && p.zetaVehicle >= 0, 'Damping ratios must be nonnegative.');
if p.zetaBridge > 0
    warning('VBVI:BridgeDamping', ...
        'Only the modal and FEM models include mechanical bridge damping.');
end
p.Lp1 = p.xp - p.Lp/2;
p.Lp2 = p.xp + p.Lp/2;
assert(p.Lp1 >= 0 && p.Lp2 <= p.L, 'The patch must lie within the span.');
p.EI = p.E*p.I;
p.h = (12*p.I/p.b)^(1/3);
Ep = 1/p.s11;
h0 = (p.hp^2*(Ep-p.E) + p.h^2*p.E)/(2*(p.hp*(Ep-p.E) + p.h*p.E));
p.theta = p.d31*p.bp*(h0-p.hp/2)/p.s11;
p.Ce = (p.eps33T - p.d31^2/p.s11)*p.Lp*p.bp/p.hp;
assert(isfinite(p.Ce) && p.Ce > 0, 'The effective capacitance must be positive.');

omega1 = (pi/p.L)^2*sqrt(p.EI/p.m);
omega2 = 4*omega1;
p.a0 = 2*p.zetaBridge*omega1*omega2/(omega1 + omega2);
p.a1 = 2*p.zetaBridge/(omega1 + omega2);
p.cv = 2*p.zetaVehicle*sqrt(p.kv*p.mv);
p.T = p.L/p.v;
p.N_time = max(2,ceil(p.T/targetDt));
p.dt = p.T/p.N_time;   % End the last step at the far support.

% The first-mode moving-load pair uses the same modal normalization.
p.M1 = p.m*p.L/2;
p.omega1 = omega1;
p.omegaD = pi*p.v/p.L;
p.chi = p.theta*2*pi/(p.m*p.L^2)*(cos(pi*p.Lp2/p.L)-cos(pi*p.Lp1/p.L));
p.S = -p.mv*p.g/p.M1;

%% 3. Solve the four models
fprintf('R = %.6g MOhm, crossing = %.6g s, dt = %.6g s\n', p.R/1e6, p.T, p.dt);
[time, vTheory] = VBVI_Theory_Solver(p);
[tModal, vModal] = VBVI_SemiTheory_Solver(p, nModes);
[tFEM, vFEM] = VBVI_FEM_Solver(p, nElements);
[tDirect, vDirect] = VBVI_DirectIntegration_Solver(p);

assert(isequal(time,tModal,tFEM,tDirect), 'The solvers returned different time grids.');
methodNames = {'Closed-form solution','Semi-theoretical solution','FEM','Direct integration'};
voltage = [vTheory; vModal; vFEM; vDirect];
assert(isequal(size(voltage),[4,numel(time)]) && isreal(voltage) ...
    && all(isfinite(voltage(:))), 'Invalid voltage history.');

% Resistive power in W. Accumulate right-endpoint samples in J, with E(0)=0.
powerW = voltage.^2/p.R;
energy = zeros(size(voltage));
energy(:,2:end) = p.dt*cumsum(powerW(:,2:end),2);
assert(all(isfinite(energy(:))) && all(all(diff(energy,1,2) >= 0)), ...
    'The load energy must be finite and nondecreasing.');

% Reverse the display polarity to match the original voltage plot.
voltagePlot = -voltage;
energyMicroJ = energy*1e6;
peakVoltage = max(abs(voltage),[],2);
finalEnergyMicroJ = energyMicroJ(:,end);
fprintf('\n%-28s %12s %16s\n','Method','Peak |V| (V)','Final E (uJ)');
for k = 1:4
    fprintf('%-28s %12.6f %16.6f\n',methodNames{k},peakVoltage(k),finalEnergyMicroJ(k));
end

% The first and fourth methods solve the same reduced model.
difference = vDirect - vTheory;
maxErrorV = max(abs(difference));
rmseV = sqrt(mean(difference.^2));
fprintf('\nDirect vs. closed form: max |dV| = %.3e V, RMSE = %.3e V\n', ...
    maxErrorV, rmseV);
if maxErrorV > 1e-7*max(1,peakVoltage(1))
    warning('VBVI:Verification','Check the closed-form roots and ODE tolerances.');
end

%% 4. Export sampled values
if saveResults
    outputDir = fullfile(fileparts(mfilename('fullpath')), 'results');
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    save(fullfile(outputDir,'vbvi.mat'), 'p','nElements','nModes','time', ...
        'methodNames','voltage','voltagePlot','powerW','energy','peakVoltage', ...
        'finalEnergyMicroJ','maxErrorV','rmseV');
    histories = array2table([time.', voltagePlot.', energyMicroJ.'], ...
        'VariableNames', {'Time_s', ...
        'ClosedForm_V','SemiTheory_V','FEM_V','Direct_V', ...
        'ClosedForm_uJ','SemiTheory_uJ','FEM_uJ','Direct_uJ'});
    writetable(histories,fullfile(outputDir,'histories.csv'));
else
    outputDir = '';
end

%% 5. Figures
if makePlots
    style = struct();
    style.font = 'Times New Roman';
    style.fontSize = 16;
    style.lineWidth = 2;
    style.markerSize = 6;
    style.position = [0.14 0.16 0.82 0.79];  % left, bottom, width, height
    style.dpi = 600;

    % Keep the original limits for the default example. Expand to show
    % all samples when another parameter set produces a larger response.
    vLimits = [-2,8];
    if min(voltagePlot(:)) < vLimits(1) || max(voltagePlot(:)) > vLimits(2)
        vLimits = [min(-2,min(voltagePlot(:))), max(8,max(voltagePlot(:)))];
        vLimits = vLimits + [-1,1]*0.05*diff(vLimits);
    end
    eMax = max(3,ceil(2*max(finalEnergyMicroJ)*1.03)/2);
    plotHistories(time,voltagePlot,methodNames,'Voltage (V)',vLimits, ...
        'south',style,outputDir,'voltage');
    plotHistories(time,energyMicroJ,methodNames,'Energy ({\mu}J)',[0,eMax], ...
        'northwest',style,outputDir,'energy');

    if plotSpectrum
        % One-sided amplitude spectrum with physical DFT frequencies.
        % Do not double the DC component or an even-length Nyquist bin.
        nFFT = numel(vFEM);
        k = 0:floor(nFFT/2);
        frequency = k/(nFFT*p.dt);
        spectrum = abs(fft(vFEM))/nFFT;
        amplitude = spectrum(k+1);
        amplitude(2:ceil(nFFT/2)) = 2*amplitude(2:ceil(nFFT/2));

        [fig,ax] = newAxes(style);
        plot(ax,frequency,amplitude,'Color',[0.09 0.32 0.76], ...
            'LineWidth',style.lineWidth);
        xlim(ax,[0,min(10,0.5/p.dt)]);
        ylim(ax,[0,max(10,1.1*max(amplitude))]);
        xlabel(ax,'Frequency (Hz)');
        ylabel(ax,'Amplitude (V)');
        legend(ax,'FEM','Location','northeast','Box','off');
        savePlot(fig,outputDir,'fem_spectrum',style.dpi);
    end
end
if saveResults
    fprintf('Results saved to %s\n',outputDir);
end

%% Local graphics helpers
function plotHistories(t,Y,labels,yTitle,yLimits,location,style,outDir,name)
    [fig,ax] = newAxes(style);
    % Sparse, staggered markers distinguish almost coincident histories.
    % Every curve uses the full time grid, without any offset or smoothing.
    stride = max(1,round(numel(t)/16));
    squares = 1+floor(stride/4):stride:numel(t);
    circles = 1+floor(3*stride/4):stride:numel(t);
    width = style.lineWidth;
    h(1) = plot(ax,t,Y(1,:),'-.','Color',[0.12 0.12 0.12],'LineWidth',width);
    h(2) = plot(ax,t,Y(2,:),'--','Color',[0.83 0.16 0.13],'LineWidth',width);
    h(3) = plot(ax,t,Y(3,:),':s','Color',[0.09 0.32 0.76], ...
        'LineWidth',0.8*width,'MarkerSize',style.markerSize,'MarkerIndices',squares);
    h(4) = plot(ax,t,Y(4,:),':o','Color',[0.00 0.50 0.33], ...
        'LineWidth',0.8*width,'MarkerSize',style.markerSize,'MarkerIndices',circles);
    xlim(ax,[t(1),t(end)]);
    ylim(ax,yLimits);
    if abs(t(end)-5) < 1e-12
        xticks(ax,0:1:5);
    end
    if isequal(yLimits,[-2,8])
        yticks(ax,-2:2:8);
    elseif isequal(yLimits,[0,3])
        yticks(ax,0:0.5:3);
    end
    xlabel(ax,'Time (s)');
    ylabel(ax,yTitle,'Interpreter','tex');
    lgd = legend(ax,h,labels,'Location',location,'Box','off', ...
        'FontName',style.font,'FontSize',0.88*style.fontSize);
    if strcmp(location,'south')
        lgd.NumColumns = 2;
    end
    savePlot(fig,outDir,name,style.dpi);
end

function [fig,ax] = newAxes(style)
    fig = figure('Color','w','Units','centimeters', ...
        'Position',[3 3 21 15.2],'PaperPositionMode','auto');
    ax = axes('Parent',fig,'Units','normalized','Position',style.position, ...
        'Box','on','TickDir','in','XMinorTick','on','YMinorTick','on', ...
        'FontName',style.font,'FontSize',style.fontSize, ...
        'LineWidth',1.4,'XColor','k','YColor','k','Color','w');
    hold(ax,'on');
end

function savePlot(fig,outDir,name,dpi)
    if ~isempty(outDir)
        savefig(fig,fullfile(outDir,[name '.fig']));
        print(fig,fullfile(outDir,[name '.png']),'-dpng',sprintf('-r%d',dpi));
    end
end
