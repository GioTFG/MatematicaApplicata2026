%% -- Esercitazione 3 -- %%
%  --   Esercizio 3   --  %
%  --   Allegato 3b   --  %
%  -- Giovanni Ancora --  %
%  -- Matric.: 391457 --  %

function pp = splineLineare(x,y)
    % splineLineare Crea una spline lineare nella forma piecewise polynomial.
    %
    %   pp = splineLineare(x,y) restituisce la struttura pp, compatibile con
    %   ppVal, che rappresenta la spline lineare interpolante i punti (x,y).
    %
    %   x deve essere un vettore reale finito di ascisse strettamente crescenti.
    %   y deve essere un vettore reale finito con lo stesso numero di elementi
    %   di x. Sono richiesti almeno due punti.
    %
    %   La spline su ciascun intervallo [x(i),x(i+1)] è definita da:
    %
    %       p_i(t) = m_i*t + q_i
    %
    %   dove m_i e q_i sono il coefficiente angolare e l'intercetta del tratto.
    %
    %   Esempio:
    %       pp = splineLineare([0 1 2],[1 3 2]);
    %       valore = ppval(pp,1.5);
    
    arguments
        x double {mustBeVector,mustBeReal,mustBeFinite}
        y double {mustBeVector,mustBeReal,mustBeFinite}
    end
    
    if numel(x) < 2
        error('splineLineare:NumeroPunti', ...
            'Sono necessari almeno due punti.');
    end
    
    if numel(x) ~= numel(y)
        error('splineLineare:DimensioniIncompatibili', ...
            'X e Y devono avere lo stesso numero di elementi.');
    end
    
    x = x(:);
    y = y(:);
    
    dx = diff(x);
    if any(dx <= 0)
        error('splineLineare:AscisseNonCrescenti', ...
            'Le ascisse X devono essere strettamente crescenti.');
    end
    
    pendenze = diff(y)./dx;

    % Ogni tratto lineare è: p_i(t) = m_i * (t - x_i) + y_i
    % quindi i coefficienti per mkpp sono [m_i, y_i].
    pp = mkpp(x, [pendenze, y(1:end-1)]);
end