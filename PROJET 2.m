%%PROJET 2 : Modèle épidémiologique SEIR et estimation de paramètres 

clear all ; clc ; close all ;

% Initialisation des paramètres nominaux du modèle SEIR

% Grandeurs
beta_vrai = 0.35 ; %  Taux de transmission   en ( jour⁻¹ )
sigma_vrai = 0.20 ; %  Taux d'incubation en (jour⁻¹) => incubation = 5 jours
gamma_vrai = 0.10 ; % Taux de guérison en (jour⁻¹ )=>  Durée de contagiosité   = 10 jours
R0_vrai    = beta_vrai / gamma_vrai;  % Nombre de reproduction de base = 3.5

% Conditions initiales 
S0 = 0.999;   % Fraction initiale de susceptibles
E0 = 0.001;   % Fraction initiale d'exposés
I0 = 0.000;   % Fraction initiale d'infectieux
R0_CI = 0.000;   % Fraction initiale de rétablis

% Horizon de simulation
T_fin = 200;   % jours

% Paramètres de l'estimation

dt_obs = 2 ;  % pas d'observation  (relevé tous les deux jours)
t_obs = (0:dt_obs:T_fin)' ;   % Instants d'observation (101 points)
sigma_bruit =  0.002;   % Écart-type du bruit gaussien

fprintf('Paramètres nominaux  \nbeta* = %.2f \nsigma* = %.2f  \ngamma* = %.2f\n', ...
        beta_vrai, sigma_vrai, gamma_vrai);
fprintf('R0 = beta*/gamma* = %.2f\n', R0_vrai);
fprintf('Seuil épidémique 1/R0 = %.4f (%.1f%% de la population)\n\n', ...
        1/R0_vrai, 100/R0_vrai);


%  QUESTION 1 : PROPRIÉTÉS ANALYTIQUES DU MODÈLE

fprintf('--- QUESTION 1 : Propriétés analytiques ---\n\n');

% (a) Conservation de la population
fprintf('(a) Conservation de la population :\n');
fprintf('    d/dt(S+E+I+R) = (-beta*S*I) + (beta*S*I - sigma*E)\n');
fprintf('                   + (sigma*E - gamma*I) + (gamma*I) = 0\n');
fprintf('    => S(t)+E(t)+I(t)+R(t) = constante = S0+E0+I0+R0 = %.3f\n\n', S0+E0+I0+R0_CI);
 
%  (b) Monotonie de S et R
fprintf('(b) Monotonie :\n');
fprintf('    dS/dt = -beta*S*I < 0 (car S>0, I>0) => S strictement décroissant.\n');
fprintf('    Interprétation : un susceptible ne peut qu''etre contaminé, jamais\n');
fprintf('    récupérer sa susceptibilité => S ne peut que diminuer.\n');
fprintf('    dR/dt = gamma*I > 0 (car I>0) => R strictement croissant.\n\n');

% (c) Condition d'apparition du pic épidémique 
% Etape1 : Modèle SIR simplifié dépurvu de compartiment E

fprintf('(c) Condition du pic épidémique :\n');
fprintf('    Modele SIR : dI/dt = I*(beta*S - gamma\n)');
fprintf("Comme I > 0 pendant l'épidémie, le signe de dI/dt est celui de (beta*S − gamma) :\n" + ...
    "dI/dt > 0 =>beta*S >gamma =>S >gamma/beta=1/R0\n");
fprintf(['Le pic de I (maximum local, où dI/dt s''annule en changeant de signe \n' ...
    ' de positif à négatif) se produit donc exactement lorsque S=gamma/beta = 1/R0'])
fprintf('    1/R0 = %.4f ; le pic SIR se produit quand 28.6%% de la pop. est encore susceptible.\n', 1/R0_vrai);
 % Etape 2
fprintf(' Dans le SEIR  : dI/dt = sigma*E - gamma*I\n')
fprintf('Au pic dI/dt = 0 => sigma*E - gamma*I\n')
fprintf('Comme E > 0 au début du pic cela deplace le pic à une valeur S inférieur à 1/R0\n\n ')

% QUESTION  2 Résolution numérique

fprintf("-----QUESTION 2 : Résolution numérique -----\n\n")

% (a) Implémentation et résolution 
fprintf(" (a) Implémentation et résolution\n")

CI = [S0; E0; I0; R0_CI];
tspan = [0, T_fin];
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12, 'MaxStep', 0.1);

[t_sol, Y_sol] = ode45(@(t,Y) systeme_differentiel(t, Y, beta_vrai, sigma_vrai, gamma_vrai), tspan, CI, opts);

S_sol = Y_sol(:,1);
E_sol = Y_sol(:,2);
I_sol = Y_sol(:,3);
R_sol = Y_sol(:,4);

% (b) Traçé des courbes
fprintf('(b) Tracé des courbes\n')
figure('Name','Q2 - Solution SEIR','NumberTitle','off');
hold on;
plot(t_sol, S_sol, 'b-',  'LineWidth', 2); hold on;
plot(t_sol, E_sol, 'g-',  'LineWidth', 2);
plot(t_sol, I_sol, 'r-',  'LineWidth', 2.5);
plot(t_sol, R_sol, 'k--', 'LineWidth', 2);
hold off;
xlabel('Temps (jours)', 'FontSize', 12);
ylabel('Fraction de population', 'FontSize', 12);
title('Q2 — Dynamique du modèle SEIR (\beta^* = 0.35, \sigma^* = 0.20, \gamma^* = 0.10)', 'FontSize', 13);
legend('S(t) — Susceptibles', 'E(t) — Exposés', 'I(t) — Infectieux', ...
       'R(t) — Rétablis', 'Location', 'east', 'FontSize', 11);
grid on;
yline(1/R0_vrai, 'm:', 'LineWidth', 1.5,'Label', sprintf('1/R_0 = %.3f', 1/R0_vrai));

% (c) Pic épidémique 
fprintf(' (c) Pic épidémique \n\n')
[I_max,idx_pic] =max(I_sol) ;
t_pic = t_sol(idx_pic) ; 
S_au_pic = S_sol(idx_pic) ;
fprintf('    Instant du pic    : t = %.1f jours\n', t_pic);
fprintf('    Intensité du pic  : I_max = %.4f (%.2f%% de la population)\n', I_max, I_max*100);
fprintf('    S au moment du pic: S(t_pic) = %.4f\n', S_au_pic);
fprintf('    Valeur 1/R0       : %.4f\n', 1/R0_vrai);
if S_au_pic < 1/R0_vrai
    fprintf('    => S(t_pic) < 1/R0 : le compartiment E a bien decale le pic vers le bas.\n\n');
else
    fprintf('    => S(t_pic) > 1/R0 (comportement attendu pour petit E(0)).\n\n');
end

% (d) Vérification de la conservation
 fprintf(' (d) Vérification de la conservation.\n\n');
conservation = S_sol + E_sol + I_sol + R_sol;
 erreur_conservation = max(abs(conservation - 1));
 if erreur_conservation<=1e-10
     fprintf("S(t) + E(t) + I(t) + R(t)  = 1 à touit instant t\n")
 else
     fprintf('Erreur ! ')
 end
 fprintf('    Erreur maximale |S+E+I+R - 1| = %.2e\n', erreur_conservation);
 fprintf('    (Précision numerique du solveur ode45 avec RelTol=1e-10)\n\n');

fprintf(' Taille finale de l''épidémie : R(T_fin) = %.4f (%.2f%% de la population)\n',  R_sol(end), R_sol(end)*100);
fprintf(' Fraction finale saine  : S(T_fin) = %.4f (%.2f%% de la population)\n\n',S_sol(end), S_sol(end)*100);

% QUESTION 3 : SENSIBILITÉ À β
fprintf('--- QUESTION 3 : Sensibilité à beta ---\n\n');

% (a) Résolution numérique avec variation β
fprintf('(a) Résolution numérique avec variation β\n\n')
beta_vec = linspace(0.1, 0.6, 100);
N_beta   = length(beta_vec);
I_max_vec = zeros(1, N_beta);
R_inf_vec = zeros(1, N_beta);
for k = 1:N_beta
    [~, Yk] = ode45(@(t,Y) systeme_differentiel(t, Y, beta_vec(k), sigma_vrai, gamma_vrai) , tspan, CI, opts);
    I_max_vec(k) = max(Yk(:,3));
    R_inf_vec(k) = 1 - Yk(end,1);
end
% Seuil épidémique
beta_seuil = gamma_vrai;  % R0 = 1 <=> beta = gamma

% (b) Traçé des courbes en fonction de β
fprintf("(b) Traçé des courbes en fonction de β\n\n");
figure('Name','Q3 - Sensibilité à beta','NumberTitle','off');
subplot(2,1,1);
plot(beta_vec, I_max_vec*100, 'r-', 'LineWidth', 2); hold on;
xline(beta_seuil, 'k--', 'LineWidth', 1.5, 'Label', '\beta_{seuil} = \gamma^* (R_0=1)');
yline(5, 'b:', 'LineWidth', 1.5, 'Label', 'I_{max} = 5%');
xlabel('\beta (jour^{-1})', 'FontSize', 11);
ylabel('Pic I_{max} (% population)', 'FontSize', 11);
title('Q3b — Pic épidémique I_{max} en fonction de \beta', 'FontSize', 12);
grid on;

subplot(2,1,2);
plot(beta_vec, R_inf_vec*100, 'b-', 'LineWidth', 2); hold on;
xline(beta_seuil, 'k--', 'LineWidth', 1.5, 'Label', 'R_0 = 1');
xlabel('\beta (jour^{-1})', 'FontSize', 11);
ylabel('Taille finale R(\infty) (% population)', 'FontSize', 11);
title('Q3b — Taille finale de l''épidémie en fonction de \beta', 'FontSize', 12);
grid on;

% (c) Valeur de beta pour Imax < 0.05
fprintf("(c) Valeur de beta pour Imax < 0.05\n\n");
idx_05 = find(I_max_vec >= 0.05, 1, 'first');
if ~isempty(idx_05)
    beta_seuil05 = beta_vec(idx_05);
    R0_seuil05 = beta_seuil05 / gamma_vrai;
    fprintf('  Valeur de beta pour I_max = 5%% : beta ≈ %.3f j^-1 (R0 = %.2f)\n', ...
            beta_seuil05, R0_seuil05);
    fprintf('  Actions pour reduire beta :\n');
    fprintf(['    - Réduire la fréquence des contacts : confinement, distanciation sociale,' ...
        '\n' ...
        'fermeture des écoles ']);
    fprintf('    - Réduire la probabilité de transmission : port du masque, hygiène des mains\n\n');
end
% QUESTION 4 : GÉNÉRATION DES DONNÉES SYNTHÉTIQUES BRUITÉES

fprintf('-----QUESTION 4 : Données synthétiques bruitées ---\n\n');
% (a) Simulation aves les vrais valeurs 
fprintf(' (a) Simulation aves les vrais valeurs \n\n');
[t_ref, Y_ref] = ode45(@(t,Y) systeme_differentiel(t, Y, beta_vrai, sigma_vrai, gamma_vrai),tspan, CI, opts);

% Interpolation aux instants d'observation
I_ref_obs = interp1(t_ref, Y_ref(:,3), t_obs, 'pchip');
% Génération du bruit reproductible
rng(4444);   % Graine fixée pour la reproductibilité (OBLIGATOIRE selon l'énoncé)
bruit = sigma_bruit * randn(size(t_obs));
I_obs = I_ref_obs + bruit;
I_obs = max(I_obs, 0);   % Garantir la positivité physique
fprintf('  Données générées : %d points, t in [0, %d] jours, pas = %d jours\n', length(t_obs), T_fin, dt_obs);
fprintf('  Bruit gaussien   : N(0, sigma_b^2), sigma_b = %.3f\n', sigma_bruit);
fprintf('  Amplitude du bruit vers pic : %.1f%%\n', sigma_bruit/I_max*100);

 % (b)Tracé des courbes des données bruitées
fprintf("\n(b)Tracé des courbes des données bruitées\n\n");
figure('Name','Q4 - Données bruitées','NumberTitle','off');
plot(t_ref, Y_ref(:,3)*100, 'b-', 'LineWidth', 2.5, 'DisplayName', 'I(t) vraie');
hold on;
plot(t_obs, I_obs*100, 'r.', 'MarkerSize', 10, 'DisplayName', 'I_{obs}(t_k) bruitées');
xlabel('Temps (jours)', 'FontSize', 12);
ylabel('Fraction infectieuse I (% population)', 'FontSize', 12);
title('Q4 — Données synthétiques bruitées superposées à la vraie courbe', 'FontSize', 13);
legend('FontSize', 11, 'Location', 'northeast');
grid on;
fprintf('\n');

% QUESTION 5 : ESTIMATION DES PARAMÈTRES (PROBLÈME INVERSE)
fprintf('-----QUESTION  5 : Estimation des paramètres-----\n\n ');

% (a) Implémentation de la fonction coût 
fprintf("(a) Implémentation de la fonction coût \n\n")
% Point de départ de l'optimisation (donné par l'énoncé)
p0 = [0.50; 0.15; 0.08];
fprintf('Point de départ : beta0=%.2f, sigma0=%.2f, gamma0=%.2f\n', p0(1), p0(2), p0(3));
fprintf('Écarts initiaux : beta=+%.0f%%, sigma=%.0f%%, gamma=%.0f%%\n', ...
        abs(p0(1)-beta_vrai)/beta_vrai*100, ...
        abs(p0(2)-sigma_vrai)/sigma_vrai*100, ...
        abs(p0(3)-gamma_vrai)/gamma_vrai*100);

% (b) Minimisation de la fonction  de coût 
fprintf("(b) Minimisation de la fonction  de coût \n\n");
% Options fminsearch : tolérance fine, beaucoup d'itérations
opts_fmin = optimset('TolFun', 1e-12, 'TolX', 1e-12,  'MaxFunEvals', 20000, 'MaxIter', 10000,   'Display', 'off');
% Minimisation de la fonction coût J(beta, sigma, gamma)
[p_est, J_opt] = fminsearch(@(p) cout_SEIR(p, t_obs, I_obs, CI, T_fin), p0, opts_fmin);
beta_est  = p_est(1);
sigma_est = p_est(2);
gamma_est = p_est(3);
R0_est    = beta_est / gamma_est;
% (c) Calcul de l'erreur relative sur les différents paramètres et estimation  
fprintf(" (c) Calcul de l'erreur relative sur les différents paramètres \n\n")

% Erreurs relatives
e_beta  = abs(beta_est  - beta_vrai)  / beta_vrai  * 100;
e_sigma = abs(sigma_est - sigma_vrai) / sigma_vrai * 100;
e_gamma = abs(gamma_est - gamma_vrai) / gamma_vrai * 100;

fprintf('\nRésultats de l''estimation :\n');
fprintf('%-10s %-12s %-12s %-12s\n', 'Param.', 'Vraie valeur', 'Estimée', 'Erreur rel.');
fprintf('%s\n', repmat('-', 1, 48));
fprintf('%-10s %-12.4f %-12.4f %-10.2f%%\n', 'beta',  beta_vrai,  beta_est,  e_beta);
fprintf('%-10s %-12.4f %-12.4f %-10.2f%%\n', 'sigma', sigma_vrai, sigma_est, e_sigma);
fprintf('%-10s %-12.4f %-12.4f %-10.2f%%\n', 'gamma', gamma_vrai, gamma_est, e_gamma);
fprintf('\n  R0 vrai     : %.4f\n', R0_vrai);
fprintf('  R0 estimé   : %.4f\n', R0_est);
fprintf('  J_min       : %.6e\n', J_opt);

% Identification du paramètre le mieux/moins bien estimé
[~, idx_best]  = min([e_beta, e_sigma, e_gamma]);
[~, idx_worst] = max([e_beta, e_sigma, e_gamma]);
noms = {'beta', 'sigma', 'gamma'};
fprintf('  Mieux estimé : %s (erreur = %.2f%%)\n', noms{idx_best},  min([e_beta, e_sigma, e_gamma]));
fprintf('  Moins bien   : %s (erreur = %.2f%%)\n', noms{idx_worst}, max([e_beta, e_sigma, e_gamma]));
fprintf('  Explication : sigma (durée incubation) est peu visible dans I(t) seul\n');
fprintf('  car le compartiment E n''est pas observé directement.\n\n');

% Simulation avec paramètres estimés
[t_est, Y_est] = ode45(@(t,Y) systeme_differentiel(t, Y, beta_est, sigma_est, gamma_est),tspan, CI, opts);
 
% (d) Tracé des courbes 
fprintf(" (d) Tracé des courbes \n\n");
figure('Name','Q5 -Estimation vers Vraie courbe','NumberTitle','off');
plot(t_ref, Y_ref(:,3)*100, 'b-', 'LineWidth', 2.5, 'DisplayName', ...
     sprintf('Vraie : ;\\beta^*=%.2f, \\sigma^*=%.2f, \\gamma^*=%.2f', ...
             beta_vrai, sigma_vrai, gamma_vrai));
hold on;
plot(t_obs, I_obs*100, 'k.', 'MarkerSize', 8, 'DisplayName', 'I_{obs} (bruitées)');
plot(t_est, Y_est(:,3)*100, 'r--', 'LineWidth', 2, 'DisplayName', ...
     sprintf('Estimée : \\beta=%.3f, \\sigma=%.3f, \\gamma=%.3f', ...
             beta_est, sigma_est, gamma_est));
xlabel('Temps (jours)', 'FontSize', 12);
ylabel('Fraction infectieuse I (% population)', 'FontSize', 12);
title('Q5d — Comparaison : vraie courbe / données / courbe estimée', 'FontSize', 13);
legend('Location', 'best');
grid on;
fprintf("\nLa courbe estimée se superpose bien à la vraie courbe même si les" + ...
    " paramètres ne sont pas\n exactement égaux aux vraie valeurs" + ...
    "ce qui illustre le phénomène d'identifiabilité pratique \n\n");

%  QUESTION 6 : ANALYSE DE LA SURFACE DE LA FONCTION COÛT
fprintf('--- QUESTION 6 : Géométrie de la fonction coût ---\n\n');
 % (a) Tracé  des courbes pour analyser l'allure de J
 fprintf(" (a) Tracé  des courbes pour analyser l'allure de J\n\n")
N_coupe = 150;  % Nombre de points par coupe

% Coupe selon beta
beta_coupe  = linspace(0.1, 0.8, N_coupe);
J_beta = arrayfun(@(b) cout_SEIR([b; sigma_vrai; gamma_vrai], t_obs, I_obs, CI, T_fin),beta_coupe);

% Coupe selon sigma
sigma_coupe = linspace(0.05, 0.50, N_coupe);
J_sigma = arrayfun(@(s) cout_SEIR([beta_vrai; s; gamma_vrai], t_obs, I_obs, CI, T_fin), ...
                    sigma_coupe);

% Coupe selon gamma
gamma_coupe = linspace(0.03, 0.30, N_coupe);
J_gamma = arrayfun(@(g) cout_SEIR([beta_vrai; sigma_vrai; g], t_obs, I_obs, CI, T_fin), ...
                    gamma_coupe);
figure('Name','Q6 - Surface de la fonction coût','NumberTitle','off');
subplot(1,3,1);
semilogy(beta_coupe, J_beta, 'b-', 'LineWidth', 2);
xline(beta_vrai, 'r--', 'LineWidth', 1.5, 'Label', '\beta^*');
xlabel('\beta (jour^{-1})', 'FontSize', 11);
ylabel('J(\beta, \sigma^*, \gamma^*)', 'FontSize', 10);
title('Coupe selon \beta', 'FontSize', 12); grid on;

subplot(1,3,2);
semilogy(sigma_coupe, J_sigma, 'g-', 'LineWidth', 2);
xline(sigma_vrai, 'r--', 'LineWidth', 1.5, 'Label', '\sigma^*');
xlabel('\sigma (jour^{-1})', 'FontSize', 11);
ylabel('J(\beta^*, \sigma, \gamma^*)', 'FontSize', 10);
title('Coupe selon \sigma', 'FontSize', 12); grid on;

subplot(1,3,3);
semilogy(gamma_coupe, J_gamma, 'm-', 'LineWidth', 2);
xline(gamma_vrai, 'r--', 'LineWidth', 1.5, 'Label', '\gamma^*');
xlabel('\gamma (jour^{-1})', 'FontSize', 11);
ylabel('J(\beta^*, \sigma^*, \gamma)', 'FontSize', 10);
title('Coupe selon \gamma', 'FontSize', 12); grid on;
sgtitle('Q6 — Coupes de la fonction coût J autour des vraies valeurs', 'FontSize', 13);

% Interprètation
fprintf("Dans chaque direction, la fonction coût présente un unique minimum local,\n" + ...
    " qui coïncide à la précision numérique près avec le minimum global de cette" + ...
    " coupe \n: la fonction est donc unimodale dans chacune des trois directions étudiées\n\n")
% (b) Analyse et comparaison de la géométrie de J
fprintf("(b) Analyse et comparaison de la géométrie de J\n")

fprintf('Analyse de la géométrie de J :\n');
fprintf('  La fonction coût est UNIMODALE (un seul minimum) dans chaque direction.\n');
fprintf('  Courbure relative (indicateur qualitatif) :\n');
fprintf('    - J selon beta  : minimum AIGU (forte courbure)  => beta bien identifiable\n');
fprintf('    - J selon sigma : minimum PLAT( faible courbure)  => sigma mal identifiable\n');
fprintf('      (I(t) seul ne suffit pas a distinguer différentes durées d''incubation)\n');
fprintf('    - J selon gamma : minimum AIGU  => gamma bien identifiable\n');

%(c) Impact sur  fminsearch et fiabilité de l'estimation
fprintf(' (c) Impact sur  fminsearch et fiabilité de l''estimation\n')
fprintf('  Le mauvais conditionnement en sigma explique l''erreur plus élevée sur cet\n');
fprintf('  paramètre et peut ralentir la convergence de fminsearch.\n\n');
fprintf("Le paramètre le plus diffcile à estimer est donc σ : ce n'est pas un défaut  \n " + ...
    "de l'algorithme d'optimisation, mais une limite intrinsèque du problème inverse\n" + ...
    " lui-même - les données disponibles (seulement I(t), bruité) ne contiennent \n" + ...
    "simplement pas assez d'information pour contraindre précisément la durée" + ...
    " d'incubation\n\n.");

% QUESTION 7 : CONCLUSION ET LIMITES DU MODELE
% Voir rapport


%++++++++++ Fonctions locales++++++++

% --- EDO du modèle SEIR ---
function  dY = systeme_differentiel(~,Y,beta,sigma,gamma) 
    % Y = [S; E; I; R] — fractions de population (normalisées à 1)
    S = Y(1); E = Y(2); I = Y(3); % R = Y(4) (non utilisé directement)
    dY = zeros(4,1);
    dY(1) = -beta * S * I;                    % dS/dt
    dY(2) =  beta * S * I - sigma * E;        % dE/dt
    dY(3) =  sigma * E    - gamma * I;        % dI/dt
    dY(4) =  gamma * I;                       % dR/dt
end


% --- Fonction coût J(beta, sigma, gamma) — Équation (19) ---
function J = cout_SEIR(p, t_obs, I_obs, CI, T_fin)
    % Extraction des paramètres avec contrainte de positivité
    beta  = p(1);
    sigma = p(2);
    gamma = p(3);

    % Pénalité grande si paramètres non physiques (négatifs ou nuls)
    PENALITE = 1e10;
    if beta <= 0 || sigma <= 0 || gamma <= 0
        J = PENALITE;
        return;
    end

    % Résolution numérique du système SEIR
    opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, 'MaxStep', 0.5);
    try
        [t_num, Y_num] = ode45(@(t,Y) systeme_differentiel(t, Y, beta, sigma, gamma),  [0, T_fin], CI, opts);
    catch
        J = PENALITE;
        return;
    end

    % Interpolation de I aux instants d'observation
    I_modele = interp1(t_num, Y_num(:,3), t_obs, 'pchip', 'extrap');

    % Calcul de la somme des carrés des résidus (Éq. 19)
    residus = I_obs - I_modele;
    J = sum(residus.^2);
end


