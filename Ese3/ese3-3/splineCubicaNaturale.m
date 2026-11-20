%% -- Esercitazione 3 -- %%
%  --   Esercizio 3   --  %
%  --   Allegato 3c   --  %
%  -- Giovanni Ancora --  %
%  -- Matric.: 391457 --  %

function pp = splineCubicaNaturale(x,y)
    % splineCubicaNaturale() Costruisce una spline cubica naturale.
    %   pp = splineCubicaNaturale(x,y) restituisce la struttura PP (polinomio a tratti) compatibile
    %   con ppVal, interpolando i punti (x,y) mediante una spline cubica
    %   naturale (i momenti secondi agli estremi sono nulli).
    %
    %   x e y devono essere vettori numerici reali, finiti, della stessa
    %   lunghezza, con le ascisse strettamente crescenti.
    %
    %   La spline è costruita risolvendo la matrice tridiagonale dei momenti.
    
    arguments
        x {mustBeNumeric,mustBeReal,mustBeFinite,mustBeVector}
        y {mustBeNumeric,mustBeReal,mustBeFinite,mustBeVector}
    end
    
    % Conversione in vettori colonna
    x = x(:);
    y = y(:);
    
    if numel(x) ~= numel(y)
        error('splineCubicaNaturale:Dimensioni', ...
            'X e Y devono avere la stessa lunghezza.');
    end
    
    if numel(x) < 2
        error('splineCubicaNaturale:PuntiInsufficienti', ...
            'Sono necessari almeno due punti.');
    end
    
    % h contiene le lunghezze dei sottointervalli tra ascisse consecutive.
    h = diff(x);
    if any(h <= 0)
        error('splineCubicaNaturale:AscisseNonCrescenti', ...
            'Le ascisse devono essere strettamente crescenti.');
    end
    
    n = numel(x);
    
    momenti = zeros(n,1);
    m = n - 2;
    
    if m > 0
        % Pendenze dei tratti tra punti consecutivi.
        pendenze = diff(y)./h;
    
        % Matrice tridiagonale del sistema lineare per i momenti interni.
        % Le tre diagonali sono sotto-diagonale, diagonale principale e sopra-diagonale.
        A = spdiags( ...
            [ ...
                h(1:m), ...
                2*(h(1:m) + h(2:m+1)), ...
                h(2:m+1) ...
            ], ...
            -1:1, m, m ...
        );
    
        % Termine noto del sistema.
        d = 6*(pendenze(2:m+1) - pendenze(1:m));
    
        % Determinazione dei momenti interni
        momenti(2:n-1) = A\d;
    end
    
    % Determinazione dei polinomi cubici su ogni intervallo.
    % mkpp vuole una riga per intervallo, con i coefficienti in ordine:
    % [termine di grado 3, grado 2, grado 1, termine noto].
    coefficienti = [ ...
        (momenti(2:end)-momenti(1:end-1))./(6*h), ...
        momenti(1:end-1)/2, ...
        (y(2:end)-y(1:end-1))./h - ...
        h.*(2*momenti(1:end-1)+momenti(2:end))/6, ...
        y(1:end-1) ...
    ];
    
    for i = 1:n-1
        c = coefficienti(i,:);
        fprintf('Tratto %d su [%g, %g]:\n', i, x(i), x(i+1));
        fprintf('  S_%d(t) = (%g)*(t-%g)^3 + (%g)*(t-%g)^2 + (%g)*(t-%g) + (%g)\n', ...
            i, c(1), x(i), c(2), x(i), c(3), x(i), c(4));
    end

    pp = mkpp(x,coefficienti);
end
