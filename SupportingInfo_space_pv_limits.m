%% =====================================================================
%  Supplementary MATLAB code
%  Detailed-balance (Shockley-Queisser) efficiency limits for space
%  photovoltaics under the AM0 spectrum, computed WITH and WITHOUT a
%  cerium-doped borosilicate coverglass. The coverglass is treated with a
%  wavelength-dependent complex refractive index N(lambda) = n - i*k over
%  300-1200 nm, from which transmission and reflectance are obtained via
%  the Fresnel equations and Beer-Lambert absorption (Ce UV edge).
%
%  Companion to: N. Sonwalkar, "Revising the Shockley-Queisser Limit for
%  Space Photovoltaics ...", Adaptive Waves Inc.
%
%  Requirements: base MATLAB R2016b+ (local functions in scripts) or GNU
%  Octave 6+. No toolboxes required (uses fminbnd, trapz, interp1).
%  Author: Adaptive Waves team.  Supported by NSF SBIR Award No. 2127034.
% =====================================================================

clear; clc; close all;

%% ---------- 1. Physical constants (SI) ----------
q   = 1.602176634e-19;    % elementary charge, C
h   = 6.62607015e-34;     % Planck constant, J s
cc  = 2.99792458e8;       % speed of light, m/s
kB  = 1.380649e-23;       % Boltzmann constant, J/K
hc_eVnm = 1239.841984;    % h*c in eV*nm  (E[eV] = hc_eVnm / lambda[nm])

%% ---------- 2. Solar (AM0) and environment parameters ----------
Ts     = 5772;            % effective solar photosphere temperature, K
G_AM0  = 1361;            % AM0 solar constant, W/m^2  (TSI scale)
Tref   = 300;             % classical reference cell temperature, K
C0     = 273.15;          % 0 deg C in K
theta_sun = deg2rad(0.266);              % solar-disk half-angle
Omega_sun = pi*sin(theta_sun)^2;         % projected solar-disk etendue, sr

%% ---------- 3. Energy grid and AM0 proxy spectrum ----------
% Detailed-balance energy grid (eV). 0.30-6.0 eV spans 207-4133 nm.
E_eV = linspace(0.05, 6.00, 8000).';
Ej   = E_eV*q;                            % photon energy in Joules

% AM0 proxy = 5772 K blackbody photon flux diluted to 1361 W/m^2.
% Hemispherical spectral photon flux (photons m^-2 s^-1 eV^-1):
phi_bb = (2*pi/(h^3*cc^2)) .* Ej.^2 ./ (exp(Ej/(kB*Ts))-1) * q;
P_bb   = trapz(E_eV, Ej.*phi_bb);         % integrated irradiance of raw BB, W/m^2
phi_AM0 = phi_bb * (G_AM0/P_bb);          % scaled to the solar constant
Pin    = trapz(E_eV, Ej.*phi_AM0);        % = G_AM0 by construction, W/m^2
fprintf('AM0 proxy integrated irradiance = %.1f W/m^2\n', Pin);

%% ---------- 4. Ce-doped borosilicate coverglass optical model ----------
%  Real part n(lambda): Sellmeier dispersion of a borosilicate crown
%  (BK7 coefficients used as a coverglass proxy; replace with measured
%   data for a specific product such as CMG/CMX if available).
%  Imag part k(lambda): cerium UV absorption edge near 350 nm.
lam_nm = (300:1:1200).';                  % wavelength grid, nm  (as requested)
lam_um = lam_nm/1000;

% --- Sellmeier (borosilicate proxy) ---
B1=1.03961212; B2=0.231792344; B3=1.01046945;
Cs1=0.00600069867; Cs2=0.0200179144; Cs3=103.560653;
n_glass = sqrt(1 + B1*lam_um.^2./(lam_um.^2-Cs1) ...
                 + B2*lam_um.^2./(lam_um.^2-Cs2) ...
                 + B3*lam_um.^2./(lam_um.^2-Cs3));

% --- Cerium UV-absorption extinction coefficient k(lambda) ---
% Sigmoidal edge: transparent (k~1e-7) for lambda >> lam_cut, absorbing
% (k~k_ce) for lambda << lam_cut. Tune lam_cut / w_edge / k_ce to a
% measured transmission curve for the exact coverglass.
lam_cut = 335;      % nm, ~50% edge position
w_edge  = 10;       % nm, edge width
k_ce    = 3.0e-3;   % peak UV extinction coefficient
k_floor = 1.0e-7;   % residual bulk extinction in the visible/NIR
k_glass = k_floor + k_ce ./ (1 + exp((lam_nm - lam_cut)/w_edge));

% --- coverglass geometry ---
d_cover = 100e-6;   % coverglass thickness, m (100 um typical; try 150e-6)
n_air   = 1.0;      % incident medium
n_adh   = 1.50;     % cell-side adhesive / encapsulant (near index-matched)

% --- Fresnel reflectance at normal incidence (complex index) ---
% R = |(N1 - N2)/(N1 + N2)|^2  with N = n - i k
Rf = ((n_glass - n_air).^2 + k_glass.^2) ./ ((n_glass + n_air).^2 + k_glass.^2); % front air/glass
Rb = ((n_glass - n_adh).^2 + k_glass.^2) ./ ((n_glass + n_adh).^2 + k_glass.^2); % back glass/adhesive

% --- bulk absorption (Beer-Lambert) ---
alpha_abs = 4*pi*k_glass ./ (lam_nm*1e-9);     % absorption coefficient, 1/m
Tbulk     = exp(-alpha_abs*d_cover);

% --- incoherent multiple-reflection transmission and reflectance ---
Tcov_lam = (1-Rf).*(1-Rb).*Tbulk ./ (1 - Rf.*Rb.*Tbulk.^2);
Rcov_lam = Rf + (1-Rf).^2 .* Rb .* Tbulk.^2 ./ (1 - Rf.*Rb.*Tbulk.^2);
Acov_lam = 1 - Tcov_lam - Rcov_lam;            % absorptance (bookkeeping)

% --- optional oblique incidence (angle-of-incidence, s/p average) ---
% Set aoi_deg > 0 to model off-normal sun; 0 = normal incidence.
aoi_deg = 0;
if aoi_deg > 0
    th1 = deg2rad(aoi_deg);
    th2 = asin(n_air*sin(th1)./n_glass);       % Snell (real-part)
    rs = (n_air*cos(th1) - n_glass.*cos(th2)) ./ (n_air*cos(th1) + n_glass.*cos(th2));
    rp = (n_glass*cos(th1) - n_air.*cos(th2)) ./ (n_glass*cos(th1) + n_air.*cos(th2));
    Rf = 0.5*(rs.^2 + rp.^2);
    Tbulk = exp(-alpha_abs*d_cover./cos(th2));
    Tcov_lam = (1-Rf).*(1-Rb).*Tbulk ./ (1 - Rf.*Rb.*Tbulk.^2);
    Rcov_lam = Rf + (1-Rf).^2 .* Rb .* Tbulk.^2 ./ (1 - Rf.*Rb.*Tbulk.^2);
end

% --- map coverglass transmission onto the detailed-balance energy grid ---
lam_of_E = hc_eVnm ./ E_eV;                    % nm for each E
Tcov_E = zeros(size(E_eV));
inrng  = (lam_of_E>=300) & (lam_of_E<=1200);
Tcov_E(inrng) = interp1(lam_nm, Tcov_lam, lam_of_E(inrng), 'linear');
Tcov_E(lam_of_E<300) = 0;                      % deep UV blocked by Ce
% IR beyond 1200 nm: glass transparent, Fresnel-only from n at 1200 nm
n_ir = n_glass(end);
Rf_ir = (n_ir-n_air)^2/(n_ir+n_air)^2;
Rb_ir = (n_ir-n_adh)^2/(n_ir+n_adh)^2;
Tcov_E(lam_of_E>1200) = (1-Rf_ir)*(1-Rb_ir);

fprintf('Coverglass mean visible (400-800 nm) transmission = %.3f\n', ...
        mean(Tcov_lam(lam_nm>=400 & lam_nm<=800)));

% NOTE: this Fresnel + Ce-edge model yields ~0.957 visible transmission and a
% realistic UV cut-off, and therefore gives coverglass-limited efficiencies a
% few tenths of a percent BELOW the flat 0.96 high-pass approximation used in
% the main text (e.g. GaAs 300 K: 26.7%% here vs 27.3%% with the flat model).
% This physical optical model is the more accurate of the two.

%% ---------- 5. Detailed-balance limits: bare vs coverglass ----------
mats = {'Si',1.12; 'GaAs',1.42; 'InGaP',1.86};
temps = [C0, Tref, C0+150];      % 0 C, 300 K, 150 C
tlabels = {'0 C','300 K','150 C'};

fprintf('\n=== Single-junction detailed-balance efficiency (%%) ===\n');
fprintf('%-8s %-8s | %8s %8s\n','Material','T','bare','+cover');
for it = 1:numel(temps)
    Tc = temps(it);
    for im = 1:size(mats,1)
        Eg = mats{im,2};
        rb = db_cell(Eg, Tc, [],     E_eV, phi_AM0, q,h,cc,kB, 1.0, Pin);
        rc = db_cell(Eg, Tc, Tcov_E, E_eV, phi_AM0, q,h,cc,kB, 1.0, Pin);
        fprintf('%-8s %-8s | %7.2f  %7.2f\n', mats{im,1}, tlabels{it}, ...
                100*rb.eta, 100*rc.eta);
    end
end

% Optimum-gap ceiling vs temperature, bare and coverglass
Eg_scan = linspace(0.5,3.0,251).';
fprintf('\n=== Optimum-gap ceiling ===\n');
etaB_T = zeros(numel(Eg_scan), numel(temps));
etaC_T = zeros(numel(Eg_scan), numel(temps));
for it = 1:numel(temps)
    Tc = temps(it);
    for ie = 1:numel(Eg_scan)
        etaB_T(ie,it) = db_cell(Eg_scan(ie),Tc,[],    E_eV,phi_AM0,q,h,cc,kB,1.0,Pin).eta;
        etaC_T(ie,it) = db_cell(Eg_scan(ie),Tc,Tcov_E,E_eV,phi_AM0,q,h,cc,kB,1.0,Pin).eta;
    end
    [mB,iB]=max(etaB_T(:,it)); [mC,iC]=max(etaC_T(:,it));
    fprintf('T=%-6s bare  %.2f%% @ %.2f eV | +cover %.2f%% @ %.2f eV\n', ...
        tlabels{it}, 100*mB, Eg_scan(iB), 100*mC, Eg_scan(iC));
end

%% ---------- 6. Loss decomposition (Alharbi-Kais), bare, 300 K ----------
[Lu,Lt,Lr,Et] = deal(zeros(size(Eg_scan)));
for ie = 1:numel(Eg_scan)
    [Lu(ie),Lt(ie),Lr(ie),Et(ie)] = db_losses(Eg_scan(ie),Tref,E_eV,phi_AM0,q,h,cc,kB,Pin);
end

%% ---------- 7. Angular-restriction bound and thermal compensation ----------
dVoc_bound = @(Tc) (kB*Tc/q)*log(pi/Omega_sun);   % volts
fprintf('\n=== Angular-restriction voltage bound (solar disk) ===\n');
fprintf('ln(pi/Omega_sun) = %.3f ; slope = %.3f mV/K\n', ...
        log(pi/Omega_sun), 1e3*(kB/q)*log(pi/Omega_sun));
for Tc = [C0, Tref, C0+150]
    fprintf('  Tc=%3.0f C : dVoc = %.0f mV\n', Tc-C0, 1e3*dVoc_bound(Tc));
end
% GaAs Voc temperature coefficient: bare vs solar-disk-restricted
f_full = Omega_sun/pi;
dT = 4; T1=298; T2=302;
Voc_bare = @(ang) db_cell(1.42,T2,[],E_eV,phi_AM0,q,h,cc,kB,ang,Pin).Voc ...
                - db_cell(1.42,T1,[],E_eV,phi_AM0,q,h,cc,kB,ang,Pin).Voc;
fprintf('GaAs dVoc/dT bare   = %+.3f mV/K\n', 1e3*Voc_bare(1.0)/dT);
fprintf('GaAs dVoc/dT restr. = %+.3f mV/K\n', 1e3*Voc_bare(f_full)/dT);

%% ---------- 8. Triple-junction reference (series, current-matched) ----------
gaps3 = [1.86 1.42 0.67];
fprintf('\n=== 3J InGaP/GaAs/Ge detailed-balance limit ===\n');
for it = 1:numel(temps)
    Tc=temps(it);
    eB = db_multijunction(gaps3,Tc,[],    E_eV,phi_AM0,q,h,cc,kB,Pin);
    eC = db_multijunction(gaps3,Tc,Tcov_E,E_eV,phi_AM0,q,h,cc,kB,Pin);
    fprintf('T=%-6s bare %.2f%% | +cover %.2f%%\n', tlabels{it}, 100*eB, 100*eC);
end

%% ---------- 9. Illustrative 5-year LEO radiation degradation ----------
RF = @(phi,C,phiref) max(1 - C.*log10(1+phi./phiref), 0);   % remaining factor
Phi5 = 3e14;                    % 1-MeV e-equiv fluence over 5 yr (illustrative)
years = linspace(0,5,51).';
Tc_op = C0+80;                  % sunlit operating temperature
C_Si=0.11; C_GaAs=0.055;        % Pmax hardness coefficients (illustrative)
etaGaAs0 = db_cell(1.42,Tc_op,Tcov_E,E_eV,phi_AM0,q,h,cc,kB,1.0,Pin).eta;
etaSi0   = db_cell(1.12,Tc_op,Tcov_E,E_eV,phi_AM0,q,h,cc,kB,1.0,Pin).eta;
etaGaAs_t = etaGaAs0 * RF(Phi5*years/5, C_GaAs, 1e14);
etaSi_t   = etaSi0   * RF(Phi5*years/5, C_Si,   1e14);
fprintf('\n=== 5-yr LEO EOL (illustrative, 80 C, 100 um cover) ===\n');
fprintf('GaAs %.2f%% -> %.2f%% (%.1f%% retained)\n', ...
        100*etaGaAs_t(1),100*etaGaAs_t(end),100*etaGaAs_t(end)/etaGaAs_t(1));
fprintf('Si   %.2f%% -> %.2f%% (%.1f%% retained)\n', ...
        100*etaSi_t(1),100*etaSi_t(end),100*etaSi_t(end)/etaSi_t(1));

%% ---------- 10. Figures ----------
% (a) coverglass n, k
figure('Name','Coverglass index'); 
yyaxis left;  plot(lam_nm,n_glass,'LineWidth',1.6); ylabel('refractive index n');
yyaxis right; semilogy(lam_nm,k_glass,'LineWidth',1.6); ylabel('extinction coeff. k');
xlabel('wavelength (nm)'); title('Ce-doped borosilicate coverglass: n(\lambda), k(\lambda)');
grid on; xlim([300 1200]);

% (b) coverglass transmission / reflectance
figure('Name','Coverglass T,R');
plot(lam_nm,100*Tcov_lam,'LineWidth',1.8); hold on;
plot(lam_nm,100*Rcov_lam,'LineWidth',1.8);
plot(lam_nm,100*Acov_lam,'--','LineWidth',1.2);
xlabel('wavelength (nm)'); ylabel('percent'); ylim([0 100]); xlim([300 1200]);
legend('Transmission','Reflectance','Absorptance','Location','east'); grid on;
title('Ce-doped coverglass: Fresnel + Ce-edge T, R, A');

% (c) efficiency vs bandgap, bare vs coverglass, at 300 K
figure('Name','Efficiency vs Eg');
plot(Eg_scan,100*etaB_T(:,2),'LineWidth',1.8); hold on;
plot(Eg_scan,100*etaC_T(:,2),'LineWidth',1.8);
xlabel('band gap E_g (eV)'); ylabel('detailed-balance efficiency (%)');
legend('bare (AM0)','+ Ce coverglass','Location','northeast'); grid on;
title('Single-junction limit under AM0 (300 K): bare vs coverglass');

% (d) loss decomposition (stacked)
figure('Name','Loss decomposition');
area(Eg_scan, 100*[Et, Lr, Lt, Lu]); 
xlabel('band gap E_g (eV)'); ylabel('fraction of AM0 power (%)');
legend('\eta_{max}','L_r','L_{th}','L_{unabs}','Location','east');
title('SQ loss decomposition under AM0 (300 K)'); xlim([0.5 3]); ylim([0 100]);

% (e) 5-yr radiation degradation
figure('Name','Radiation'); 
plot(years,100*etaGaAs_t,'LineWidth',1.8); hold on;
plot(years,100*etaSi_t,'LineWidth',1.8);
xlabel('mission time (years)'); ylabel('deployed efficiency (%)');
legend('GaAs','TOPCon-Si','Location','northeast'); grid on;
title('Illustrative 5-year LEO radiation degradation');

fprintf('\nDone. Adjust d_cover, lam_cut, w_edge, k_ce for a specific coverglass.\n');

%% ===================== LOCAL FUNCTIONS =====================
function out = db_cell(Eg,Tc,Tcov,E_eV,phi,q,h,cc,kB,ang,Pin)
% Single-junction detailed-balance operating point.
    if isempty(Tcov), Tcov = ones(size(E_eV)); end
    Ej = E_eV*q;
    phiT = phi.*Tcov;
    m  = E_eV >= Eg;
    Jsc = q * trapz(E_eV(m), phiT(m));               % A/m^2
    integrand = (2*pi/(h^3*cc^2)) .* Ej.^2 .* exp(-Ej/(kB*Tc)) * q;
    J0  = q * ang * trapz(E_eV(m), integrand(m));
    Vt  = kB*Tc/q;
    Voc = Vt*log(Jsc/J0 + 1);
    negP = @(V) -V.*(Jsc - J0*(exp(V/Vt)-1));
    Vmp  = fminbnd(negP, 0, Voc);
    Jmp  = Jsc - J0*(exp(Vmp/Vt)-1);
    out.eta = Vmp*Jmp/Pin;
    out.Voc = Voc; out.Vmp = Vmp; out.Jsc = Jsc; out.Jmp = Jmp;
    out.FF  = (Vmp*Jmp)/(Voc*Jsc);
end

function [Lu,Lt,Lr,eta] = db_losses(Eg,Tc,E_eV,phi,q,h,cc,kB,Pin)
% Alharbi-Kais exact loss decomposition (bare cell, gamma=1).
    r = db_cell(Eg,Tc,[],E_eV,phi,q,h,cc,kB,1.0,Pin);
    V = r.Vmp; Ej = E_eV*q;
    ng = trapz(E_eV(E_eV>=Eg), phi(E_eV>=Eg));            % above-gap photon flux
    Ic = q*ng;                                            % (unused, clarity)
    % recombination photon flux at Vmp
    integrand = (2*pi/(h^3*cc^2)) .* Ej.^2 .* exp(-Ej/(kB*Tc)) * q;
    J0 = q*trapz(E_eV(E_eV>=Eg), integrand(E_eV>=Eg));
    nr = J0*(exp(V/(kB*Tc/q))-1)/q;
    mlo = E_eV < Eg;  mhi = E_eV >= Eg;
    Lu = trapz(E_eV(mlo), phi(mlo).*Ej(mlo))/q/Pin;
    Lt = trapz(E_eV(mhi), (phi(mhi).*(Ej(mhi)-Eg*q)))/q/Pin;
    Lr = (V*nr + (Eg - V)*ng)/Pin;
    eta = r.eta;
end

function eta = db_multijunction(gaps,Tc,Tcov,E_eV,phi,q,h,cc,kB,Pin)
% Series, current-matched detailed-balance multijunction.
    if isempty(Tcov), Tcov = ones(size(E_eV)); end
    gaps = sort(gaps,'descend'); N = numel(gaps);
    Ej = E_eV*q; Vt = kB*Tc/q; phiT = phi.*Tcov;
    Jg = zeros(N,1); J0 = zeros(N,1);
    for i = 1:N
        if i==1, hi = Inf; else, hi = gaps(i-1); end
        m = (E_eV>=gaps(i)) & (E_eV<hi);
        Jg(i) = q*trapz(E_eV(m), phiT(m));
        integrand = (2*pi/(h^3*cc^2)) .* Ej.^2 .* exp(-Ej/(kB*Tc)) * q;
        J0(i) = q*trapz(E_eV(m), integrand(m));
    end
    Jsc = min(Jg);
    Jscan = linspace(0, Jsc*0.999, 3000);
    Pbest = 0;
    for J = Jscan
        if any(J>=Jg), continue; end
        Vt_tot = sum(Vt*log((Jg - J)./J0 + 1));
        Pbest = max(Pbest, Vt_tot*J);
    end
    eta = Pbest/Pin;
end
