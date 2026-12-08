%% -- Esercitazione 5 -- %%
%  --   Esercizio 1   --  %
%  --   Allegato 1a   --  %
%  -- Giovanni Ancora --  %
%  -- Matric.: 391457 --  %

% - Pulizia Workspace
format default; clear; clc; close all;

% Cose che mi servono per la stampa
modalitaStampa = false;

% - Funzioni date
syms x;
casi(1).fun = sin(x) .* cos(x);
casi(1).a   = 0;
casi(1).b   = pi/2;

casi(2).fun = x.^3 - exp(x);
casi(2).a   = 0;
casi(2).b   = 2;

% - Errore dato
errCercato = 1/2 * 10^-3;

% - Maggiorazione del numero di intervalli minimo
mMaggTrap = arrayfun(@(s) maggiorazioneNumIntervalliTrapezio(s.fun, s.a, s.b, errCercato), casi);
mMaggSimp = arrayfun(@(s) maggiorazioneNumIntervalliSimpson(s.fun, s.a, s.b, errCercato), casi);

% - Calcolo degli integrali "reali"
I = arrayfun(@(c) integral(matlabFunction(c.fun), c.a, c.b), casi);

% - Regola del trapezio
IntTrap = cell(1, numel(casi));
for i = 1:numel(casi)         % Si cicla per ogni funzione nella tabella casi
    fun = casi(i).fun; a = casi(i).a; b = casi(i).b;
    mMaggioratoTrap = mMaggTrap(i);

    IntTrap{i} = arrayfun(@(m) ...                              % Si calcola l'approssimazione
        integraleTrapezio(matlabFunction(fun), a, b, m), ...    % per tutti gli m fino al maggiorato
        [1:mMaggioratoTrap] ...
    );
end

erroriRealiTrap = cellfun(@(v,k) abs(v - I(k)), IntTrap, num2cell(1:numel(casi)), UniformOutput = false);
mRealeTrap = cellfun(@(c) find(c < errCercato, 1, 'first'), erroriRealiTrap);

% - Regola di Cavalieri-Simpson
IntSimp = cell(1, numel(casi));
for i = 1:numel(casi)
    fun = casi(i).fun; a = casi(i).a; b = casi(i).b;
    mMaggioratoSimp = mMaggSimp(i);

    IntSimp{i} = arrayfun(@(m) ...
        integraleSimpson(matlabFunction(fun), a, b, m), ...
        [1:mMaggioratoSimp] ...
    );
end

erroriRealiSimp = cellfun(@(v,k) abs(v - I(k)), IntSimp, num2cell(1:numel(casi)), UniformOutput = false);
mRealeSimp = cellfun(@(c) find(c < errCercato, 1, 'first'), erroriRealiSimp);

% Output
disp("Numero minimo di intervalli per avere un errore minore di " + string(errCercato) + ": trapezio vs. Simpson" + newline);

disp(table( ...
    mMaggTrap(:), mRealeTrap(:), mMaggSimp(:), mRealeSimp(:), ...
    VariableNames= {'Trapezio (maggiorato)', 'Trapezio (reale)', ...
                    'Simpson (maggiorato)', 'Simpson (reale)'}, ...
    RowNames= cellstr(string([casi.fun])) ...
));


% Grafici
if ~modalitaStampa
    for i = 1:numel(casi)
        fun = matlabFunction(casi(i).fun); a = casi(i).a; b = casi(i).b;
        numIntervalliStampa = 2;

        hStampa = (b-a)/numIntervalliStampa;
        xNodi = a:hStampa:b;
        fNodi = fun(xNodi);

        % Grafico funzione + integrali approssimati
        xq = linspace(a, b, 100);
        fq = fun(xq);

        figure;
        grFunz = plot(xq, fq, 'r-', LineWidth=3);
        hold on;
        grid on; grid minor;

        title({ ...
            "Funzione e approssimazioni a confronto", ...
            "$f(x) = " + latex(subs(casi(i).fun, x, x)) + "$",
            ...
        }, Interpreter = 'latex', FontSize= 16);

        for j = 1:numel(xNodi)-1
            xa = xNodi(j);
            xb = xNodi(j+1);
            xm = (xa + xb)/2;

            xLoc = [xa, xm, xb];
            yLoc = fun(xLoc);

            pLoc = polyfit(xLoc, yLoc, 2);
            xPlot = linspace(xa, xb, 50);
            yPlot = polyval(pLoc, xPlot);

            grPol2 = plot(xPlot, yPlot, 'g-.', 'LineWidth', 1.5);
            fill([xPlot fliplr(xPlot)], [zeros(size(yPlot)) fliplr(yPlot)], ...
                'g', 'EdgeColor', 'none', 'FaceAlpha', 0.08);
        end

        grPol1 = plot(xNodi, fNodi, 'b--', LineWidth=1.5);
        grTrapezio = fill( ...
            [xNodi fliplr(xNodi)], [zeros(size(fNodi)) fliplr(fNodi)], 'b', ...
            EdgeColor='none', FaceAlpha=0.1...
            );

        plot([xNodi; xNodi], [zeros(size(fNodi)); fNodi], 'k:', LineWidth=1);
        grNodi = plot(xNodi, fNodi, 'k.', MarkerSize=15);

        yMin = min([fq, fNodi]);
        yMax = max([fq, fNodi]);

        if yMin >= 0
            ylim([0, 1.1*yMax]);
        elseif yMax <= 0
            ylim([1.1*yMin, 0]);
        else
            margine = 0.1 * (yMax - yMin);
            ylim([yMin - margine, yMax + margine]);
        end

        legend( ...
            [grFunz, grNodi, grPol1, grPol2], ...
            { ...
                "$f(x)$", ...
                "Estremi dell'intervallo", ...
                "Approssimazione con regola dei trapezi", ...
                "Approssimazione con regola di Simpson" ...
            }, ...
            Interpreter= 'latex', ...
            Location= 'best', ...
            FontSize= 16 ...
        );

        
        hold off;

        figure;
        mMaggTr = mMaggTrap(i); mRealeTr = mRealeTrap(i);
        mMaggSi = mMaggSimp(i); mRealeSi = mRealeSimp(i);

        xqTr = 1:mMaggTr; xqSi = 1:mMaggSi;
        errqTr = erroriRealiTrap{i};
        errqSi = erroriRealiSimp{i};

        errMaggTr = arrayfun(@(m) erroreMaggioratoTrapezio(casi(i).fun, a, b, m), xqTr);
        errMaggSi = arrayfun(@(m) erroreMaggioratoSimpson(casi(i).fun, a, b, m), xqSi);

        grErrTr = plot(xqTr, errqTr, 'b--', LineWidth=1.5);
        hold on;
        grErrSi = plot(xqSi, errqSi, 'g--', LineWidth=1.5);

        grErrMaggTr = plot(xqTr, errMaggTr, 'b-.', LineWidth=1.5);
        grErrMaggSi = plot(xqSi, errMaggSi, 'g-.', LineWidth=1.5);

        grToll = yline(errCercato, 'r-', LineWidth=2);
        
        idxTr = find(errqTr <= errCercato, 1, 'first');
        idxSi = find(errqSi <= errCercato, 1, 'first');

        plot(xqTr(idxTr), errqTr(idxTr), 'ko', MarkerSize=8);
        text(xqTr(idxTr), errqTr(idxTr), "  m = " + xqTr(idxTr), ...
            Color= 'r', FontSize= 14, VerticalAlignment= 'bottom', HorizontalAlignment='left');
        plot(xqSi(idxSi), errqSi(idxSi), 'ko', MarkerSize=8);
        text(xqSi(idxSi), errqSi(idxSi), "  m = " + xqSi(idxSi), ...
            Color= 'r', FontSize= 14, VerticalAlignment= 'bottom', HorizontalAlignment='left');
        plot(xqTr(end), errMaggTr(end), 'ko', MarkerSize=8);
        text(xqTr(end), errMaggTr(end), "  m = " + xqTr(end), ...
            Color= 'r', FontSize= 14, VerticalAlignment= 'bottom', HorizontalAlignment='left');
        plot(xqSi(end), errMaggSi(end), 'ko', MarkerSize=8);
        text(xqSi(end), errMaggSi(end), "  m = " + xqSi(end), ...
            Color= 'r', FontSize= 14, VerticalAlignment= 'bottom', HorizontalAlignment='left');

        title( ...
            { ...
                "Confronto tra maggiorazione ed errore reale", ...
                "$f(x) = " + latex(casi(i).fun) + "$" ...
            }, ...
            Interpreter= 'latex', FontSize=16 ...
        );

        legend( ...
            [grErrMaggTr, grErrTr, grErrMaggSi, grErrSi, grToll], ...
            { ...
                "Errore maggiorato con i trapezi", ...
                "Errore reale con i trapezi", ...
                "Errore maggiorato con Simpson", ...
                "Errore reale con Simpson", ...
                "Errore cercato: $\frac{1}{2}10^{-3}$" ...
            }, Interpreter='latex', Location= 'best', FontSize=16 ...
        )

        grid on; grid minor;
        xscale('log'); yscale('log');
        xlim([1, max(mMaggTr, mMaggSi)])
        hold off;
    end
    
end

if modalitaStampa
    publish("Ese5/ese1a.m", "pdf"); 
end


% --- Funzioni

% - Funzione per il calcolo della maggiorazione
function m = maggiorazioneNumIntervalliTrapezio(fSym, a, b, tol)
    arguments
        fSym (1,1) sym                              % Funzione simbolica
        a (1,1) double                              % Estremo inferiore dell'intervallo
        b (1,1) double {mustBeGreaterThan(b,a)}     % Estremo superiore dell'intervallo
        tol (1,1) double {mustBePositive}           % Tolleranza, errore cercato
    end

    syms x;
    deriv2Sym = diff(fSym, x, 2);
    deriv2 = matlabFunction(deriv2Sym);
    maxDeriv = max([ ...
        abs(deriv2(a)), ...
        abs(deriv2(b)), ...
        abs(deriv2(fminbnd(@(x) -abs(deriv2(x)), a, b))) ...
    ]);
    m = ceil(sqrt(((b-a)^3)/12 / tol * maxDeriv));
end

function m = maggiorazioneNumIntervalliSimpson(fSym, a, b, tol)
    arguments
        fSym (1,1) sym                              % Funzione simbolica
        a (1,1) double                              % Estremo inferiore dell'intervallo
        b (1,1) double {mustBeGreaterThan(b,a)}     % Estremo superiore dell'intervallo
        tol (1,1) double {mustBePositive}           % Tolleranza, errore cercato
    end
    
    syms x;
    deriv4Sym = diff(fSym, x, 4);     % Derivata quarta
    deriv4 = matlabFunction(deriv4Sym);

    maxDeriv = max([ ...
        abs(deriv4(a)), ...
        abs(deriv4(b)), ...
        abs(deriv4(fminbnd(@(x) -abs(deriv4(x)), a, b)))...
    ]);
    
    m = ceil(nthroot(((b-a)^5)/(2880 * tol) * maxDeriv, 4));
end

% - Funzione per la regola del trapezio
function I = integraleTrapezio(f, a, b, n)
    arguments
        f (1,1) function_handle                     % Funzione di cui approssimare l'integrale
        a (1,1) double                              % Estremo inferiore dell'intervallo
        b (1,1) double {mustBeGreaterThan(b, a)}    % Estremo superiore dell'intervallo
        n (1,1) {mustBeInteger, mustBePositive}     % Numero di sottointervalli
    end

    h = (b - a) / n;
    xq = a:h:b;
    yq = f(xq);

    I = h / 2 * (yq(1) + 2*sum(yq(2:end-1)) + yq(end));
end

% - Funzione per la regola di Simpson
function I = integraleSimpson(f, a, b, n)
    arguments
        f (1,1) function_handle                     % Funzione di cui approssimare l'integrale
        a (1,1) double                              % Estremo inferiore dell'intervallo
        b (1,1) double {mustBeGreaterThan(b,a)}     % Estremo superiore dell'intervallo
        n (1,1) {mustBeInteger, mustBePositive}     % Numero di sottointervalli (in cui
    end                                               % si applica una singola volta la
                                                      % regola di Simpson)

    h = (b-a) / (2*n);
    xq = a:h:b;
    yq = f(xq);

   
    I = h/3 * ( ... % h/6 diventa h/3 perché ho diviso in due h prima per non
        ...         % avere il calcolo del punto medio dentro qui
        yq(1) + ...
        4 * sum(yq(2:2:end-1)) + ...
        2 * sum(yq(3:2:end-2)) + ...
        yq(end) ...
    );
end                                                   

% Funzioni inverse di maggiorazioneNum... Usate per i grafici
function e = erroreMaggioratoTrapezio(fSym, a, b, m)
syms x;
f2 = matlabFunction(diff(fSym, x, 2));
M2 = max([ ...
    abs(f2(a)), ...
    abs(f2(b)), ...
    abs(f2(fminbnd(@(t) -abs(f2(t)), a, b))) ...
    ]);
e = ((b - a)^3) / (12 * m^2) * M2;
end

function e = erroreMaggioratoSimpson(fSym, a, b, m)
syms x;
f4 = matlabFunction(diff(fSym, x, 4));
M4 = max([ ...
    abs(f4(a)), ...
    abs(f4(b)), ...
    abs(f4(fminbnd(@(t) -abs(f4(t)), a, b))) ...
    ]);
e = ((b - a)^5) / (2880 * m^4) * M4;
end