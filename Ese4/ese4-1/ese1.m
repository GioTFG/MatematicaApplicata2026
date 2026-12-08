%% -- Esercitazione 4 -- %%
%  --   Esercizio 1   --  %
%  --   Allegato 1a   --  %
%  -- Giovanni Ancora --  %
%  -- Matric.: 391457 --  %

%-- Pulizia workspace
clear; clc; close all;

%-- Definizioni funzioni di prova
syms x;
funzioni = {
    x + 0.5;
    5*x^2 - 6*x + 2;
    x^5 - 3*x^2 + x + 1.5;
    exp(x) - 1;
    sin(5*x) + 1;
    1 / (2 - x);
};

%-- Formula di quadratura interpolatoria
quadraturaInterpolatoria = cellfun(@(e) ...
    (2/3)*subs(e, x, 0) + (1/3)*subs(e, x, 1) + (1/6)*subs(diff(e, x), x, 0), ...
    funzioni);
integrali = cellfun(@(e) int(e, x, 0, 1), funzioni);

% Calcolo polinomio interpolatorio per f(0), f(1), f'(0)
% Usati puramente per i grafici
pInterpolanti = cellfun(@(f) simplify( ...
    subs(f, x, 0) + ...
    subs(diff(f, x), x, 0)*x + ...
    (subs(f, x, 1) - subs(f, x, 0) - subs(diff(f, x), x, 0))*x^2), ...
    funzioni, 'UniformOutput', false);


%-- Resti
resto = integrali - quadraturaInterpolatoria;

%-- Output leggibile tabulato
nomiRiga = "f" + (1:numel(funzioni))';

T = table( ...
    integrali, ...
    double(integrali), ...
    quadraturaInterpolatoria, ...
    double(quadraturaInterpolatoria), ...
    resto, ...
    double(resto), ...
    'RowNames', nomiRiga, ...
    'VariableNames', ["IntegraleAnalitico", "IntegraleDecimale", ...
    "Quadratura", "QuadraturaDecimale", "Errore", "ErroreDecimale"]);

disp(T)

%-- Grafici
xq = linspace(0, 1);
fq = cellfun(@(e) subs(e, x, xq), funzioni, UniformOutput=false);
pq = cellfun(@(e) subs(e, x, xq), pInterpolanti, UniformOutput=false);

% - Grafici
for i = 1:numel(funzioni)

    figure;
    gr1 = plot(xq, fq{i}, "r-", LineWidth=1.5);
    hold on;

    gr2 = plot(xq, pq{i}, "b--", LineWidth=1.3);

    title({ ...
        "Grafico 1A - " + i, ...
        "$f(x) = " + latex(funzioni{i}) + "$" ...
    }, Interpreter="latex", FontSize=18);

    xlabel('x');
    legend( ...
        [gr1 gr2], ...
        {"$f(x)$", "$p_{2}(x)$"}, ...
        Interpreter="latex", ...
        Location="best", ...
        FontSize=15 ...
    )

    grid on; grid minor;

    hold off;

end