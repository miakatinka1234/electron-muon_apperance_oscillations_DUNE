
clear;
clc;

%% Neutrino oscillation parameters (NuFIT 6.1, NO)

th12 = 0.5892;
th23 = 0.7556;
th13 = 0.1505;

dm21 = 7.537e-5;       % eV^2
dm31 = 2.511e-3;       % eV^2

%% DUNE-like experimental setup

L = 1300;               % km
rho = 2.85;             % g/cm^3
Ye = 0.50;

E = linspace(0.05,10,5000);  % GeV

delta_values = [pi/2, 0, pi];

P_exact = zeros(length(delta_values),length(E));

%% Physical constants

GF = 1.1663787e-5;           % GeV^-2
mu = 1.66053906660e-24;      % g
cm_to_GeVinv = 5.067730716e13;

% Convert baseline to natural units (GeV^-1)
L_GeVinv = L*1e5*cm_to_GeVinv;

% Electron number density
Ne_cm3 = Ye*rho/mu;

% Convert electron density to GeV^3
Ne_GeV3 = Ne_cm3/cm_to_GeVinv^3;

% Matter potential V = sqrt(2)*GF*Ne
Vmatter = sqrt(2)*GF*Ne_GeV3;  % GeV

%% Loop over CP phases

for d = 1:length(delta_values)

    delta_CP = delta_values(d);

    %% Construct PMNS matrix

    c12 = cos(th12);
    s12 = sin(th12);

    c23 = cos(th23);
    s23 = sin(th23);

    c13 = cos(th13);
    s13 = sin(th13);

    U = [ ...
        c12*c13, ...
        s12*c13, ...
        s13*exp(-1i*delta_CP);

        -s12*c23-c12*s23*s13*exp(1i*delta_CP), ...
         c12*c23-s12*s23*s13*exp(1i*delta_CP), ...
         s23*c13;

         s12*s23-c12*c23*s13*exp(1i*delta_CP), ...
        -c12*s23-s12*c23*s13*exp(1i*delta_CP), ...
         c23*c13
        ];

    %% Mass-squared matrix

    M2 = diag([0, dm21, dm31]);  % eV^2

    %% Calculate probability at each energy

    for j = 1:length(E)

        % Convert neutrino energy to eV
        E_eV = E(j)*1e9;

        % Vacuum Hamiltonian (eV)
        Hvac = U*M2*U'/(2*E_eV);

        % Matter potential (eV)
        V_eV = Vmatter*1e9;

        % Full Hamiltonian in flavour basis
        H = Hvac + diag([V_eV,0,0]);

        % Convert baseline to eV^-1
        L_eVinv = L*5.067730716e9;

        % Diagonalise Hamiltonian
        [W,D] = eig(H);

        % Evolution operator
        S = W*diag(exp(-1i*diag(D)*L_eVinv))*W';

        % Muon neutrino survival probability
        P_exact(d,j) = abs(S(1,2))^2;

    end
end
%% Plot results
figure; hold on;

cols = {'g','r','b'};
h = gobjects(1,3);
for d = 1:3
    h(d) = plot(E, P_exact(d,:), [cols{d} '-'], 'LineWidth', 1);
end

% Search windows around the 1st and 2nd oscillation maxima (GeV)
% Vacuum estimate: E = 2*1.267*dm31*L/((2n-1)*pi) ~ 2.6 GeV (n=1), 0.9 GeV (n=2)
win = [1.8 3.5;     % first maximum
    0.6 1.2];    % second maximum


for d = 1:3
    for n = 1:2
        idx = find(E >= win(n,1) & E <= win(n,2));
        [pk, i] = max(P_exact(d,idx));
        Epk = E(idx(i));
        % vertical line from the x-axis (0) up to the peak
        plot([Epk Epk], [0 pk], [cols{d} '--'], 'LineWidth', 1, ...
            'HandleVisibility','off');
        plot(Epk, pk, [cols{d} 'o'], 'MarkerFaceColor', cols{d}, ...
            'MarkerSize', 5, 'HandleVisibility','off');
    end
  
end


ylim([0 0.1]); xlim([0.5 10]);
set(gca, 'XScale','log', 'FontSize',14);
xticks([0.5 1 2 3 4 5 6 7 8 9 10]);

xlabel('E_\nu (GeV)', 'FontSize',18);
ylabel('P(\nu_\mu \rightarrow \nu_e)', 'FontSize',20);
legend(h, {'\delta_{CP} = \pi/2','\delta_{CP} = 0','\delta_{CP} = \pi'}, ...
    'Location','best','FontSize',16);
grid on; box on; hold off;
