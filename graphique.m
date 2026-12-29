clear; clc; close all;
an = 365*86400;                      % 1 an en secondes

% ---------- Lecture ----------
fid = fopen('results.txt', 'r');
temps = [];  X = {}; H = {}; Nat = {};  Ex = {};
cur = [];

while true
    l = fgetl(fid);
    if ~ischar(l), break; end        % fin de fichier
    l = strtrim(l);
    if isempty(l), continue; end

    if l(1) == '='                   % fin d'un bloc : on range les colonnes
        X{end+1}   = cur(:,1);
        Nat{end+1} = cur(:,2);       % sol_naturelle
        H{end+1} = cur(:,3);         % sol Noyau de chaleur H
        Ex{end+1}  = cur(:,4);       % sol_ex
        cur = [];
        continue;
    end

    v = sscanf(l, '%f')';
    if numel(v) == 1
        temps(end+1) = v;            % ligne de temps
    else
        cur = [cur; v];              % ligne de données
    end
end
fclose(fid);

nt = numel(temps);
couleurs = jet(nt);
labels = cell(1, nt);
for n = 1:nt
    labels{n} = sprintf('t = %.0f an', temps(n)/an);
end

% ---------- Figure 1 : profils de température méthode 1 ----------
figure; hold on; grid on;
h = zeros(1, nt);
for n = 1:nt
    h(n) = plot(X{n}, Ex{n},  '-', 'Color', couleurs(n,:), 'LineWidth', 1.5);
    plot(X{n}, Nat{n}, 'o', 'Color', couleurs(n,:), 'MarkerSize', 3);
end
xlabel('x [m]');  ylabel('T [°C]');
title('Diffusion de la chaleur : exacte (trait) vs FFT (points)');
legend(h, labels, 'Location', 'northeastoutside');

% ---------- Figure 2 : profils de température méthode 2 ----------
figure; hold on; grid on;
h = zeros(1, nt);
for n = 1:nt
    h(n) = plot(X{n}, Ex{n},  '-', 'Color', couleurs(n,:), 'LineWidth', 1.5);
    plot(X{n}, H{n}, 'o', 'Color', couleurs(n,:), 'MarkerSize', 3);
end
xlabel('x [m]');  ylabel('T [°C]');
title('Diffusion de la chaleur : exacte (trait) vs Noyau de chaleur');
legend(h, labels, 'Location', 'northeastoutside');

% ---------- Figure 3 : erreur FFT naturelle / exacte ----------
figure; hold on; grid on;
for n = 1:nt
    semilogy(X{n}, abs(Nat{n} - Ex{n}) + eps, 'Color', couleurs(n,:));
end
set(gca, 'YScale', 'log');
xlabel('x [m]');  ylabel('|T_{FFT} - T_{exacte}| [°C]');
title('Erreur de la méthode naturelle');
legend(labels, 'Location', 'northeastoutside');

% ---------- Figure 4 : erreur FFT noyau de chaleur / exacte ----------
figure; hold on; grid on;
for n = 1:nt
    semilogy(X{n}, abs(H{n} - Ex{n}) + eps, 'Color', couleurs(n,:));
end
set(gca, 'YScale', 'log');
xlabel('x [m]');  ylabel('|T_{FFT} - T_{exacte}| [°C]');
title('Erreur de la méthode convolution');
legend(labels, 'Location', 'northeastoutside');
