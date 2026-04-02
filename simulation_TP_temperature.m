% =========================================================================
% Simulation TP - Asservissement et régulation de température
% Atamnia Mondher & Negreche Aaron — L3 EEA
% Université Marie et Louis Pasteur — Besançon
% =========================================================================
% Ce script simule :
%   1. La réponse indicielle du procédé (identification)
%   2. L'asservissement PI (Ziegler-Nichols) — suivi de consigne
%   3. L'asservissement PI (Ziegler-Nichols) — rejet de perturbation
%   4. L'asservissement PID (Ziegler-Nichols) — suivi de consigne
%   5. L'asservissement PID (Ziegler-Nichols) — rejet de perturbation
%   6. Comparaison PI vs PID
%   7. PI réglage expérimental amélioré
% =========================================================================
% Pour exporter les figures : elles sont sauvegardées automatiquement
% en .png dans le dossier courant — il suffit de les uploader sur Overleaf
% =========================================================================

clear; close all; clc;

%% ── 0. Paramètres du procédé identifiés ─────────────────────────────────
K  = 1.65;      % Gain statique [V/V]
tau = 1.0;      % Constante de temps [s]
Tr = 0.15;      % Retard pur [s]
Te = 0.02;      % Période d'échantillonnage [s]

% Point de fonctionnement
Y0 = 30;        % Température initiale [°C]
DeltaY = 10;    % Échelon de consigne [°C]

fprintf('=== Paramètres identifiés ===\n');
fprintf('K  = %.2f\n', K);
fprintf('tau = %.2f s\n', tau);
fprintf('Tr = %.2f s\n', Tr);
fprintf('Tr/tau = %.2f\n\n', Tr/tau);

%% ── 1. Modèle du procédé FOPDT (approximation de Padé pour le retard) ───
% On approxime e^(-Tr*s) par Padé ordre 2 pour la simulation
% e^(-Tr*s) ≈ (1 - Tr/2*s + Tr²/12*s²) / (1 + Tr/2*s + Tr²/12*s²)
num_pade = [Tr^2/12, -Tr/2, 1];
den_pade = [Tr^2/12,  Tr/2, 1];
G_pade   = tf(K * num_pade, conv([tau 1], den_pade));

fprintf('Fonction de transfert du procédé (approx. Padé ordre 2) :\n');
G_pade

%% ── 2. Calcul des coefficients Ziegler-Nichols ───────────────────────────
a = K / tau;

% PI
Kp_PI = 0.9 / (a * Tr);
Ti_PI = 3.3 * Tr;
Ki_PI = Kp_PI / Ti_PI;

% PID
Kp_PID = 1.2 / (a * Tr);
Ti_PID = 2 * Tr;
Td_PID = 0.5 * Tr;
Ki_PID = Kp_PID / Ti_PID;
Kd_PID = Kp_PID * Td_PID;

% PI amélioré expérimental (dépassement réduit)
Kp_PI_exp = 1.8;
Ti_PI_exp = 1.2;
Ki_PI_exp = Kp_PI_exp / Ti_PI_exp;

fprintf('=== Régulateurs Ziegler-Nichols ===\n');
fprintf('PI  : Kp=%.4f  Ti=%.4f s  Ki=%.4f\n', Kp_PI, Ti_PI, Ki_PI);
fprintf('PID : Kp=%.4f  Ti=%.4f s  Td=%.4f s  Ki=%.4f  Kd=%.4f\n\n', ...
        Kp_PID, Ti_PID, Td_PID, Ki_PID, Kd_PID);
fprintf('PI amélioré : Kp=%.2f  Ti=%.2f s\n\n', Kp_PI_exp, Ti_PI_exp);

%% ── 3. Fonctions de transfert des correcteurs ────────────────────────────
% PI : Kp*(1 + 1/(Ti*s)) = (Kp*Ti*s + Kp) / (Ti*s)
C_PI  = tf([Kp_PI*Ti_PI, Kp_PI],  [Ti_PI, 0]);
C_PID = tf([Kd_PID, Kp_PID, Ki_PID], [1, 0]);
C_PI_exp = tf([Kp_PI_exp*Ti_PI_exp, Kp_PI_exp], [Ti_PI_exp, 0]);

% Boucles fermées
BF_PI     = feedback(C_PI  * G_pade, 1);
BF_PID    = feedback(C_PID * G_pade, 1);
BF_PI_exp = feedback(C_PI_exp * G_pade, 1);

%% ── 4. Vecteur temps ─────────────────────────────────────────────────────
t = 0:Te:30;

%% =========================================================================
%% FIGURE 1 — Réponse indicielle du procédé (identification)
%% =========================================================================
figure('Name','Fig1 - Identification','Position',[100 100 800 400]);

% Simuler la réponse à un échelon de 1V (DeltaU = 1V)
[y_proc, t_proc] = step(G_pade, t);

plot(t_proc, Y0 + y_proc, 'b', 'LineWidth', 2); hold on;

% Annotation Tr
xline(Tr, '--', 'Color', [0.8 0.4 0], 'LineWidth', 1.5);
text(Tr+0.1, Y0+0.2, sprintf('T_r = %.2f s', Tr), ...
     'Color', [0.8 0.4 0], 'FontSize', 10);

% Annotation 63.2%
y_63 = Y0 + K * 0.632;
yline(y_63, '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1);
t_63 = Tr + tau;
xline(t_63, '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1);
text(t_63+0.1, Y0+0.1, sprintf('T_r+\\tau = %.2f s', t_63), ...
     'Color', [0.4 0.4 0.4], 'FontSize', 9);
text(0.2, y_63+0.05, '63,2% \cdot \DeltaY', ...
     'Color', [0.4 0.4 0.4], 'FontSize', 9);

% Régime permanent
yline(Y0 + K, '--', 'Color', [0.8 0.4 0], 'LineWidth', 1);
text(6, Y0+K+0.05, sprintf('Y_\\infty = %.2f V', Y0+K), ...
     'Color', [0.8 0.4 0], 'FontSize', 10);

xlabel('Temps (s)', 'FontSize', 12);
ylabel('Sortie Y (V)', 'FontSize', 12);
title('Réponse indicielle du procédé thermique — Identification', 'FontSize', 13);
legend('Réponse indicielle mesurée', 'Location', 'southeast', 'FontSize', 10);
grid on; grid minor;
xlim([0 9]); ylim([Y0-0.2 Y0+K+0.3]);
set(gca, 'FontSize', 10);

exportgraphics(gcf, 'fig1_identification.png', 'Resolution', 200);
fprintf('Figure 1 sauvegardée : fig1_identification.png\n');

%% =========================================================================
%% FIGURE 2 — Suivi de consigne PI (Ziegler-Nichols)
%% =========================================================================
figure('Name','Fig2 - PI suivi consigne','Position',[100 100 800 420]);

[y_PI, t_PI] = step(DeltaY * BF_PI, t);

consigne = DeltaY * ones(size(t));
consigne(t < 1) = 0;

% Décaler le début à t=1
[y_PI_shift, t_shift] = step(DeltaY * BF_PI, t);

plot(t, Y0 + consigne, '--', 'Color', [0.8 0.4 0], 'LineWidth', 2); hold on;
plot(t + 1, Y0 + y_PI_shift, 'b', 'LineWidth', 2);

% Bandes ±5%
yline(Y0 + DeltaY * 0.95, '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
yline(Y0 + DeltaY * 1.05, '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
text(25, Y0+DeltaY*0.95-0.5, '±5%', 'Color', [0.5 0.5 0.5], 'FontSize', 9);

% Dépassement
[y_max, idx_max] = max(y_PI_shift);
dep_pct = (y_max - DeltaY) / DeltaY * 100;
text(t(idx_max)+1+0.3, Y0+y_max+0.3, ...
     sprintf('Dépassement \\approx %.0f%%', dep_pct), ...
     'Color', 'red', 'FontSize', 10, 'FontWeight', 'bold');
plot(t(idx_max)+1, Y0+y_max, 'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r');

xlabel('Temps (s)', 'FontSize', 12);
ylabel('Température (°C)', 'FontSize', 12);
title('Asservissement PI (Ziegler-Nichols) — Suivi de consigne 30°C → 40°C', 'FontSize', 13);
legend({'Consigne Y_c', 'Réponse PI (Z.-N.)'}, 'Location', 'southeast', 'FontSize', 10);
grid on; grid minor;
xlim([0 30]); ylim([Y0-1 Y0+DeltaY+6]);
set(gca, 'FontSize', 10);

exportgraphics(gcf, 'fig2_PI_suivi_consigne.png', 'Resolution', 200);
fprintf('Figure 2 sauvegardée : fig2_PI_suivi_consigne.png\n');

%% =========================================================================
%% FIGURE 3 — Rejet de perturbation PI
%% =========================================================================
figure('Name','Fig3 - PI rejet perturbation','Position',[100 100 800 420]);

% Simulation : réponse à une perturbation en sortie
% La perturbation arrive à t=15s, amplitude -1°C
% Fonction de transfert pour la perturbation en sortie : Y/P = 1/(1 + C*G)
S_PI = feedback(tf(1,1), C_PI * G_pade); % Sensibilité

t_pert = 0:Te:20;
[y_pert_PI, ~] = step(-1 * S_PI, t_pert); % perturbation de -1°C

% Tracé : régime à 40°C puis perturbation à t=15s
t_full = 0:Te:35;
y_full = zeros(size(t_full));
idx_pert = find(t_full >= 15, 1);
y_pert_shifted = interp1(t_pert, y_pert_PI, t_full(idx_pert:end) - 15, 'linear', 0);
y_full(idx_pert:end) = y_pert_shifted;

plot(t_full, (Y0+DeltaY) + y_full, 'b', 'LineWidth', 2); hold on;
yline(Y0+DeltaY, '--', 'Color', [0.8 0.4 0], 'LineWidth', 2);

% Annotation perturbation
xline(15, '-.', 'Color', [0.5 0 0.5], 'LineWidth', 1.5);
text(15.2, Y0+DeltaY-1.5, 'Perturbation', 'Color', [0.5 0 0.5], 'FontSize', 10);

xlabel('Temps (s)', 'FontSize', 12);
ylabel('Température (°C)', 'FontSize', 12);
title('Régulateur PI — Rejet de perturbation (échelon -1°C)', 'FontSize', 13);
legend({'Réponse PI', 'Consigne Y_c = 40°C'}, 'Location', 'southeast', 'FontSize', 10);
grid on; grid minor;
xlim([0 35]); ylim([Y0+DeltaY-3 Y0+DeltaY+2]);
set(gca, 'FontSize', 10);

exportgraphics(gcf, 'fig3_PI_rejet_perturbation.png', 'Resolution', 200);
fprintf('Figure 3 sauvegardée : fig3_PI_rejet_perturbation.png\n');

%% =========================================================================
%% FIGURE 4 — Suivi de consigne PID (Ziegler-Nichols)
%% =========================================================================
figure('Name','Fig4 - PID suivi consigne','Position',[100 100 800 420]);

[y_PID_shift, ~] = step(DeltaY * BF_PID, t);

plot(t, Y0 + consigne, '--', 'Color', [0.8 0.4 0], 'LineWidth', 2); hold on;
plot(t + 1, Y0 + y_PI_shift,  'Color', [0.6 0.6 1.0], 'LineWidth', 1.5); % PI pâle
plot(t + 1, Y0 + y_PID_shift, 'b', 'LineWidth', 2);

% Bandes ±5%
yline(Y0 + DeltaY * 0.95, '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
yline(Y0 + DeltaY * 1.05, '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);

% Dépassement PID
[y_max_pid, idx_max_pid] = max(y_PID_shift);
dep_pct_pid = (y_max_pid - DeltaY) / DeltaY * 100;
text(t(idx_max_pid)+1+0.3, Y0+y_max_pid+0.3, ...
     sprintf('Dépassement \\approx %.0f%%', dep_pct_pid), ...
     'Color', 'red', 'FontSize', 10, 'FontWeight', 'bold');
plot(t(idx_max_pid)+1, Y0+y_max_pid, 'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r');

xlabel('Temps (s)', 'FontSize', 12);
ylabel('Température (°C)', 'FontSize', 12);
title('Asservissement PID (Ziegler-Nichols) — Suivi de consigne 30°C → 40°C', 'FontSize', 13);
legend({'Consigne Y_c', 'Réponse PI (réf.)', 'Réponse PID (Z.-N.)'}, ...
       'Location', 'southeast', 'FontSize', 10);
grid on; grid minor;
xlim([0 30]); ylim([Y0-1 Y0+DeltaY+6]);
set(gca, 'FontSize', 10);

exportgraphics(gcf, 'fig4_PID_suivi_consigne.png', 'Resolution', 200);
fprintf('Figure 4 sauvegardée : fig4_PID_suivi_consigne.png\n');

%% =========================================================================
%% FIGURE 5 — Rejet de perturbation PID
%% =========================================================================
figure('Name','Fig5 - PID rejet perturbation','Position',[100 100 800 420]);

S_PID = feedback(tf(1,1), C_PID * G_pade);
[y_pert_PID, ~] = step(-1 * S_PID, t_pert);

y_full_PI  = zeros(size(t_full));
y_full_PID = zeros(size(t_full));
y_full_PI(idx_pert:end)  = interp1(t_pert, y_pert_PI,  t_full(idx_pert:end)-15, 'linear', 0);
y_full_PID(idx_pert:end) = interp1(t_pert, y_pert_PID, t_full(idx_pert:end)-15, 'linear', 0);

plot(t_full, (Y0+DeltaY) + y_full_PI,  'Color', [0.6 0.6 1.0], 'LineWidth', 1.5); hold on;
plot(t_full, (Y0+DeltaY) + y_full_PID, 'b', 'LineWidth', 2);
yline(Y0+DeltaY, '--', 'Color', [0.8 0.4 0], 'LineWidth', 2);
xline(15, '-.', 'Color', [0.5 0 0.5], 'LineWidth', 1.5);
text(15.2, Y0+DeltaY-1.8, 'Perturbation', 'Color', [0.5 0 0.5], 'FontSize', 10);

xlabel('Temps (s)', 'FontSize', 12);
ylabel('Température (°C)', 'FontSize', 12);
title('Comparaison PI vs PID — Rejet de perturbation', 'FontSize', 13);
legend({'PI', 'PID', 'Consigne 40°C'}, 'Location', 'southeast', 'FontSize', 10);
grid on; grid minor;
xlim([0 35]); ylim([Y0+DeltaY-3 Y0+DeltaY+2]);
set(gca, 'FontSize', 10);

exportgraphics(gcf, 'fig5_PI_PID_rejet_perturbation.png', 'Resolution', 200);
fprintf('Figure 5 sauvegardée : fig5_PI_PID_rejet_perturbation.png\n');

%% =========================================================================
%% FIGURE 6 — PI réglage expérimental amélioré
%% =========================================================================
figure('Name','Fig6 - PI experimental','Position',[100 100 800 420]);

[y_PI_exp_shift, ~] = step(DeltaY * BF_PI_exp, t);

plot(t, Y0 + consigne, '--', 'Color', [0.8 0.4 0], 'LineWidth', 2); hold on;
plot(t + 1, Y0 + y_PI_shift,     'Color', [0.6 0.6 1.0], 'LineWidth', 1.5);
plot(t + 1, Y0 + y_PI_exp_shift, 'b', 'LineWidth', 2);

yline(Y0 + DeltaY * 0.95, '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
yline(Y0 + DeltaY * 1.05, '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
text(22, Y0+DeltaY*0.95-0.5, '±5%', 'Color', [0.5 0.5 0.5], 'FontSize', 9);

[y_max_exp, ~] = max(y_PI_exp_shift);
dep_exp = (y_max_exp - DeltaY) / DeltaY * 100;
fprintf('\nPI amélioré — Dépassement : %.1f%%\n', dep_exp);

xlabel('Temps (s)', 'FontSize', 12);
ylabel('Température (°C)', 'FontSize', 12);
title(sprintf('PI réglage expérimental amélioré (K_p=%.1f, T_i=%.1f s)', ...
      Kp_PI_exp, Ti_PI_exp), 'FontSize', 13);
legend({'Consigne Y_c', sprintf('PI Z.-N. (K_p=%.2f)', Kp_PI), ...
        sprintf('PI amélioré (K_p=%.1f)', Kp_PI_exp)}, ...
       'Location', 'southeast', 'FontSize', 10);
grid on; grid minor;
xlim([0 30]); ylim([Y0-1 Y0+DeltaY+6]);
set(gca, 'FontSize', 10);

exportgraphics(gcf, 'fig6_PI_experimental.png', 'Resolution', 200);
fprintf('Figure 6 sauvegardée : fig6_PI_experimental.png\n');

%% =========================================================================
%% RÉSUMÉ DES PERFORMANCES
%% =========================================================================
fprintf('\n=== RÉSUMÉ DES PERFORMANCES ===\n');

% Temps de réponse à 5% (chercher quand |y - DeltaY| < 0.05*DeltaY)
tol = 0.05 * DeltaY;
find_tr5 = @(y) t(find(abs(y - DeltaY) < tol & t' > 1, 1, 'first'));

try
    tr5_PI  = find_tr5(y_PI_shift);
    tr5_PID = find_tr5(y_PID_shift);
    fprintf('Temps de réponse à 5%% — PI  : %.2f s\n', tr5_PI);
    fprintf('Temps de réponse à 5%% — PID : %.2f s\n', tr5_PID);
catch
    fprintf('(Temps de réponse non convergé dans la fenêtre de simulation)\n');
end

[y_max_pi,  ~] = max(y_PI_shift);
[y_max_pid, ~] = max(y_PID_shift);
fprintf('Dépassement PI  : %.1f%%\n', (y_max_pi  - DeltaY)/DeltaY*100);
fprintf('Dépassement PID : %.1f%%\n', (y_max_pid - DeltaY)/DeltaY*100);

fprintf('\nTous les fichiers PNG ont été sauvegardés dans le dossier courant.\n');
fprintf('Uploadez-les sur Overleaf avec votre .tex pour les inclure dans le CR.\n');
