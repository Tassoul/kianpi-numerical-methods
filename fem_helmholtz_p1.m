%% =========================================================================
%  RÉSOLUTION PAR ÉLÉMENTS FINIS P1 (LAGRANGE LINÉAIRES)
%  Problème de Helmholtz Modifiée (Réaction-Diffusion)
%
%  Équation forte :
%       u - div( A * grad(u) ) = f    sur Omega = [0,L] x [0,H]
%
%  Avec ici A = 1 (diffusivité scalaire uniforme), ce qui donne :
%       u - Laplacien(u) = f
%
%  Condition aux limites :
%       grad(u) . n = 0   sur tout le bord   (Neumann homogène)
%       => pas de flux sortant, condition "isolée"
%
%  Formulation faible (point de départ de la FEM) :
%       Trouver u dans H^1(Omega) tel que pour tout v :
%       intégrale(u*v) + intégrale(grad(u).grad(v)) = intégrale(f*v)
%       soit :     a(u,v) = l(v)
%       avec :     a(u,v) = (u,v)_L2 + (grad u, grad v)_L2   [forme bilinéaire]
%                  l(v)   = (f, v)_L2                          [forme linéaire]
%
%  Après discrétisation par éléments finis P1 :
%       (M + K) * U = F
%       M : matrice de masse      (terme de réaction)
%       K : matrice de rigidité   (terme de diffusion)
%       F : vecteur second membre (terme source)
%
%  MODES DISPONIBLES :
%       'uniforme'      => f = 1 partout, solution exacte u = 1 (validation)
%       'source_locale' => chauffe circulaire concentrée au centre
%
%  Auteur  : KIANPI TASSOULA Maxime Osias
%  Date    : 2026
%  Niveau  : Master 2 — Ingénieurie Mécatronique / Calcul scientifique
% =========================================================================

clear; clc; close all;

fprintf('=============================================================\n');
fprintf('  FEM P1 — Helmholtz modifiée  |  u - Delta(u) = f\n');
fprintf('=============================================================\n\n');

%% =========================================================================
%  PARAMÈTRE PRINCIPAL : CHOIX DU MODE DE SIMULATION
% =========================================================================
%
%  'uniforme'      : f = constante sur tout le domaine
%                   => solution exacte connue u = f (vérification numérique)
%
%  'source_locale' : f = 0 partout sauf dans un disque centré au milieu
%                   => simulation d'une chauffe par induction circulaire
%                   => pas de solution analytique simple

MODE = 'source_locale';   % <-- Modifier ici : 'uniforme' ou 'source_locale'

%% =========================================================================
%  ÉTAPE 1 : DÉFINITION DE LA GÉOMÉTRIE ET DU MAILLAGE
% =========================================================================

L  = 1;    % Longueur du domaine en x [m]
H  = 1;    % Hauteur  du domaine en y [m]
nx = 30;   % Nombre de subdivisions en x
ny = 30;   % Nombre de subdivisions en y

fprintf('Paramètres géométriques :\n');
fprintf('  Domaine : [0, %.1f] x [0, %.1f]\n', L, H);
fprintf('  Grille  : %d x %d noeuds\n', nx, ny);
fprintf('  Mode    : %s\n\n', MODE);

% ---- Création des points de la grille ----
[X, Y] = meshgrid(linspace(0, L, nx), linspace(0, H, ny));
points  = [X(:), Y(:)];
num_nodes = size(points, 1);

fprintf('Nombre total de noeuds : %d\n', num_nodes);

% ---- Perturbation légère des noeuds intérieurs ----
%  Évite les triangles dégénérés (colinéaires) sur grille régulière.
%  On ne touche pas les noeuds du bord pour préserver la géométrie.

noise_amplitude = 1e-4;
interior_mask = points(:,1) > 1e-12 & points(:,1) < L - 1e-12 & ...
                points(:,2) > 1e-12 & points(:,2) < H - 1e-12;
points(interior_mask, :) = points(interior_mask, :) + ...
                           noise_amplitude * (rand(sum(interior_mask), 2) - 0.5);

% ---- Triangulation de Delaunay ----
tri      = delaunay(points(:,1), points(:,2));
num_elems = size(tri, 1);

fprintf('Nombre total d''éléments : %d\n\n', num_elems);

%% =========================================================================
%  ÉTAPE 2 : PARAMÈTRES DE LA SOURCE
% =========================================================================

f_source   = 1.0;    % Intensité de la source en mode 'uniforme'
f_chauffe  = 50.0;   % Intensité de la source en mode 'source_locale'
R_chauffe  = 0.15;   % Rayon du disque de chauffe [m]
x_mid      = L / 2;  % Centre du disque (en x)
y_mid      = H / 2;  % Centre du disque (en y)

if strcmp(MODE, 'uniforme')
    fprintf('Source f = %.1f  =>  Solution exacte attendue : u = 1 partout\n\n', f_source);
else
    fprintf('Source locale : f = %.1f dans un disque de rayon %.2f centré en (%.1f, %.1f)\n\n', ...
            f_chauffe, R_chauffe, x_mid, y_mid);
end

%% =========================================================================
%  ÉTAPE 3 : INITIALISATION DES MATRICES GLOBALES (SPARSE)
% =========================================================================

K_glob = sparse(num_nodes, num_nodes);
M_glob = sparse(num_nodes, num_nodes);
F_glob = zeros(num_nodes, 1);

%% =========================================================================
%  ÉTAPE 4 : BOUCLE D'ASSEMBLAGE SUR TOUS LES ÉLÉMENTS
% =========================================================================
%
%  Pour chaque triangle T_e :
%    K_e(i,j) = (b_i*b_j + c_i*c_j) / (4*Aire)     [rigidité]
%    M_e      = (Aire/12) * [2 1 1; 1 2 1; 1 1 2]   [masse consistante]
%    F_e(i)   = f_local * Aire / 3                   [charge]
%
%  b_i et c_i sont les dérivées des fonctions de forme P1 :
%    grad(phi_i) = [b_i, c_i] / (2*Aire)  => constant sur T_e

fprintf('Assemblage des matrices élémentaires...\n');

for e = 1:num_elems

    nodes = tri(e, :);

    x1 = points(nodes(1), :);
    x2 = points(nodes(2), :);
    x3 = points(nodes(3), :);

    % Aire du triangle
    Area = 0.5 * abs( (x2(1)-x1(1))*(x3(2)-x1(2)) ...
                    - (x3(1)-x1(1))*(x2(2)-x1(2)) );

    if Area < 1e-14
        warning('Triangle dégénéré détecté à l''élément %d (Aire = %e). Ignoré.', e, Area);
        continue;
    end

    % Coefficients des fonctions de forme (dérivées)
    b = [x2(2)-x3(2),  x3(2)-x1(2),  x1(2)-x2(2)];
    c = [x3(1)-x2(1),  x1(1)-x3(1),  x2(1)-x1(1)];

    % Matrice de rigidité élémentaire
    Ke = (b'*b + c'*c) / (4 * Area);

    % Matrice de masse élémentaire (consistante)
    Me = (Area / 12) * [2, 1, 1; 1, 2, 1; 1, 1, 2];

    % Source locale selon le mode choisi
    if strcmp(MODE, 'source_locale')
        x_c = mean(points(nodes, 1));
        y_c = mean(points(nodes, 2));
        if sqrt((x_c - x_mid)^2 + (y_c - y_mid)^2) < R_chauffe
            f_local = f_chauffe;
        else
            f_local = 0.0;
        end
    else
        f_local = f_source;
    end

    Fe = f_local * (Area / 3) * ones(3, 1);

    % Assemblage global
    K_glob(nodes, nodes) = K_glob(nodes, nodes) + Ke;
    M_glob(nodes, nodes) = M_glob(nodes, nodes) + Me;
    F_glob(nodes)        = F_glob(nodes)        + Fe;

end

fprintf('Assemblage terminé.\n');
fprintf('  Taille de la matrice globale : %d x %d\n', num_nodes, num_nodes);
fprintf('  Densité de K_glob (NNZ/N²)   : %.4f%%\n\n', ...
        nnz(K_glob) / num_nodes^2 * 100);

%% =========================================================================
%  ÉTAPE 5 : RÉSOLUTION DU SYSTÈME  (M + K) * U = F
% =========================================================================
%
%  Propriétés garanties :
%    - M + K est symétrique, définie positive
%    - Système bien posé (unicité assurée par le terme de masse M)
%    - MATLAB utilise UMFPACK pour les matrices sparse (LU creux)

fprintf('Résolution du système linéaire (M + K) * U = F...\n');
A_sys = M_glob + K_glob;
tic;
U = A_sys \ F_glob;
t_solve = toc;
fprintf('Résolution terminée en %.4f secondes.\n\n', t_solve);

%% =========================================================================
%  ÉTAPE 6 : VALIDATION (MODE UNIFORME UNIQUEMENT)
% =========================================================================

if strcmp(MODE, 'uniforme')
    u_exacte     = f_source;
    erreur_L_inf = max(abs(U - u_exacte));
    erreur_L2    = sqrt(mean((U - u_exacte).^2));

    fprintf('=== VALIDATION DE LA SOLUTION ===\n');
    fprintf('  Solution exacte : u = %.6f partout\n', u_exacte);
    fprintf('  Max(U)          : %.10f\n', max(U));
    fprintf('  Min(U)          : %.10f\n', min(U));
    fprintf('  Erreur L_inf    : %.2e  ', erreur_L_inf);
    if erreur_L_inf < 1e-8
        fprintf('[OK — Très bonne précision]\n');
    elseif erreur_L_inf < 1e-4
        fprintf('[OK — Précision acceptable]\n');
    else
        fprintf('[ATTENTION — Erreur élevée, vérifier le code]\n');
    end
    fprintf('  Erreur L2 RMS   : %.2e\n\n', erreur_L2);
else
    fprintf('=== STATISTIQUES DE LA SOLUTION (source_locale) ===\n');
    fprintf('  Max(U) = %.6f  (au centre, zone chauffée)\n', max(U));
    fprintf('  Min(U) = %.6f  (aux bords, zone froide)\n',   min(U));
    fprintf('  Moy(U) = %.6f\n\n', mean(U));
end

%% =========================================================================
%  ÉTAPE 7 : VISUALISATION ESTHÉTIQUE
% =========================================================================

fprintf('Génération des figures...\n');

% ---- Palette de couleurs personnalisée ----
cmap_hot  = hot(256);       % Chaleur : noir->rouge->jaune->blanc
cmap_jet  = parula(256);    % Solution : bleu->jaune (perceptuellement uniforme)

% ---- Figure principale : layout 1x3 ----
fig = figure('Name', 'FEM P1 — Helmholtz Modifiée', ...
             'NumberTitle', 'off', ...
             'Color', [0.12 0.12 0.15], ...
             'Position', [80, 80, 1400, 520]);

% -------------------------------------------------------
%  PANEL 1 : Surface 3D de la solution
% -------------------------------------------------------
ax1 = subplot(1, 3, 1);

trisurf(tri, points(:,1), points(:,2), U, ...
        'EdgeColor', 'none', 'FaceColor', 'interp');
colormap(ax1, parula(512));

% Éclairage 3D
lighting phong;
camlight('headlight');
material([0.3, 0.8, 0.4, 20]);

cb1 = colorbar;
cb1.Color          = [0.9 0.9 0.9];
cb1.Label.String   = 'u(x,y)';
cb1.Label.FontSize = 10;

title('Surface de la solution u(x,y)', ...
      'FontSize', 12, 'FontWeight', 'bold', 'Color', 'w');
xlabel('x [m]', 'Color', 'w'); 
ylabel('y [m]', 'Color', 'w'); 
zlabel('u(x,y)', 'Color', 'w');

set(ax1, 'Color', [0.08 0.08 0.1], ...
         'XColor', [0.7 0.7 0.7], 'YColor', [0.7 0.7 0.7], ...
         'ZColor', [0.7 0.7 0.7], 'GridColor', [0.3 0.3 0.3], ...
         'GridAlpha', 0.4);
view([-35, 30]);
axis tight;
box on;

% -------------------------------------------------------
%  PANEL 2 : Carte de chaleur (vue de dessus)
% -------------------------------------------------------
ax2 = subplot(1, 3, 2);

trisurf(tri, points(:,1), points(:,2), U, ...
        'EdgeColor', 'none', 'FaceColor', 'interp');
colormap(ax2, hot(512));
view(2);

cb2 = colorbar;
cb2.Color          = [0.9 0.9 0.9];
cb2.Label.String   = 'u(x,y)';
cb2.Label.FontSize = 10;

% Contours projetés (isovaleurs)
hold on;
num_iso = 10;
iso_vals = linspace(min(U), max(U), num_iso);
for k = 1:num_iso
    tricontour_approx(tri, points, U, iso_vals(k), ax2);
end
hold off;

title('Carte de chaleur — Vue de dessus', ...
      'FontSize', 12, 'FontWeight', 'bold', 'Color', 'w');
xlabel('x [m]', 'Color', 'w'); 
ylabel('y [m]', 'Color', 'w');

set(ax2, 'Color', [0.08 0.08 0.1], ...
         'XColor', [0.7 0.7 0.7], 'YColor', [0.7 0.7 0.7], ...
         'GridColor', [0.3 0.3 0.3], 'GridAlpha', 0.3);
axis equal tight;
box on;

% Annotation : cercle de chauffe
if strcmp(MODE, 'source_locale')
    theta_circ = linspace(0, 2*pi, 200);
    hold on;
    plot(ax2, x_mid + R_chauffe*cos(theta_circ), ...
              y_mid + R_chauffe*sin(theta_circ), ...
         'w--', 'LineWidth', 1.2);
    hold off;
end

% -------------------------------------------------------
%  PANEL 3 : Maillage
% -------------------------------------------------------
ax3 = subplot(1, 3, 3);

patch('Faces', tri, 'Vertices', points, ...
      'FaceColor', [0.1 0.35 0.55], ...
      'EdgeColor', [0.35 0.70 0.90], ...
      'EdgeAlpha', 0.5, ...
      'FaceAlpha', 0.85);

title(sprintf('Maillage P1 : %d nœuds  |  %d triangles', num_nodes, num_elems), ...
      'FontSize', 11, 'FontWeight', 'bold', 'Color', 'w');
xlabel('x [m]', 'Color', 'w'); 
ylabel('y [m]', 'Color', 'w');

set(ax3, 'Color', [0.05 0.05 0.08], ...
         'XColor', [0.7 0.7 0.7], 'YColor', [0.7 0.7 0.7], ...
         'GridColor', [0.3 0.3 0.3], 'GridAlpha', 0.3);
axis equal tight;
box on;

% Annotation : cercle de chauffe sur le maillage
if strcmp(MODE, 'source_locale')
    hold on;
    plot(ax3, x_mid + R_chauffe*cos(theta_circ), ...
              y_mid + R_chauffe*sin(theta_circ), ...
         'r-', 'LineWidth', 1.8);
    text(ax3, x_mid, y_mid + R_chauffe + 0.05, 'Zone chauffée', ...
         'Color', 'r', 'FontSize', 8, 'HorizontalAlignment', 'center');
    hold off;
end

% ---- Titre global ----
if strcmp(MODE, 'uniforme')
    titre_global = 'FEM P1  |  u - \Delta u = 1  |  Neumann homogène  |  Mode : uniforme';
else
    titre_global = sprintf('FEM P1  |  u - \\Delta u = f_{local}  |  Neumann homogène  |  Mode : source locale (R = %.2f)', R_chauffe);
end

sgtitle(titre_global, ...
        'FontSize', 13, 'FontWeight', 'bold', 'Color', 'w');

fprintf('Figures affichées.\n\n');

%% =========================================================================
%  RÉSUMÉ FINAL
% =========================================================================

fprintf('=============================================================\n');
fprintf('  RÉSUMÉ DE LA SIMULATION\n');
fprintf('=============================================================\n');
fprintf('  Équation         : u - Delta(u) = f\n');
fprintf('  Mode             : %s\n', MODE);
fprintf('  Domaine          : [0,%.1f] x [0,%.1f]\n', L, H);
fprintf('  Noeuds           : %d\n', num_nodes);
fprintf('  Éléments         : %d\n', num_elems);
fprintf('  DOF (inconnues)  : %d\n', num_nodes);
fprintf('  Temps résolution : %.4f s\n', t_solve);
if strcmp(MODE, 'uniforme')
    fprintf('  Erreur L_inf     : %.2e\n', erreur_L_inf);
end
fprintf('=============================================================\n');

%% =========================================================================
%  FONCTION LOCALE : Tracé approximatif d'isovaleurs sur maillage triangulaire
% =========================================================================
%  Note : MATLAB ne fournit pas de tricontour natif.
%  On utilise une interpolation grille régulière pour les isovaleurs.

function tricontour_approx(tri, points, U, val, ax)
    N  = 200;
    xg = linspace(min(points(:,1)), max(points(:,1)), N);
    yg = linspace(min(points(:,2)), max(points(:,2)), N);
    [Xg, Yg] = meshgrid(xg, yg);
    F  = scatteredInterpolant(points(:,1), points(:,2), U, 'linear', 'none');
    Ug = F(Xg, Yg);
    contour(ax, Xg, Yg, Ug, [val val], 'w-', 'LineWidth', 0.4);
end
