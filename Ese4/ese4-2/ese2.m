%% -- Esercitazione 4 -- %%
%  --   Esercizio 2   --  %
%  --   Allegato 2a   --  %
%  -- Giovanni Ancora --  %
%  -- Matric.: 391457 --  %

%-- Pulizia workspace
clear; clc; close all;

%-- Dati iniziali
nTot = 5;
x = [0 0.25 0.5 0.75 1];
f = [0.5000 0.4750 0.4500 0.4200 0.4000];
y = NaN(nTot + 1, numel(x)); % La prima riga sarà per y0

y(:,1) = 1; y(1, :) = 1;

%-- Calcolo con la regola del trapezio iterata
for n = 2:nTot+1
    for i = 2:numel(x)
        y(n, i) = 1 + 0.25 / 2 * (f(1)*y(n-1, 1) + 2*sum(f(2:i-1) .* y(n-1, 2:i-1)) + f(i)*y(n-1, i));
    end
end

%-- Print
data = [(0:nTot)' y];
varNames = ["n", "x=" + string(x)];

T = array2table(data, 'VariableNames', cellstr(varNames));
disp(T)
