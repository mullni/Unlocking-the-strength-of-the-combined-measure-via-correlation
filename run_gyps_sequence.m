
function E = run_gyps_sequence()
    % Construction 3: Gyarmati–Pethő–Sárközy sequence
    p = 1009;
    lambda = 2;  % choose a primitive root modulo p
    f = @(x) mod(x.^2 + 1, p);  % nemlineáris polinom

    N = p - 1;
    E = zeros(1, N);
    for n = 1:N
        lambda_n = modexp(lambda, n, p);  % lambda^n mod p
        val = mod(f(lambda_n), p);
        j = legendre_symbol(val, p);
        if j == 0
            j = 1;  % 0-t bináris konverzióval cseréljük
        end
        E(n) = j;
    end

    % Compute measures
    W = well_distribution(E);
    C2 = compute_correlation_improved(E);
    Q2_new = Q2_exact_true(E);

    % Output
    fprintf('Gy–P–S construction with p = %d and lambda = %d\n', p, lambda);
    fprintf('W(E_N) = %d\n', W);
    fprintf('C_2(E_N) = %d\n', C2);
    fprintf('Q_2^{new}(E_N) = %d\n', Q2_new);
end

% meg kell győződni róla, hogy a következő függvények is elérhetőek ugyanabban a mappában:
% modexp, legendre_symbol, jacobi, well_distribution, compute_correlation_improved, Q2_exact_true
