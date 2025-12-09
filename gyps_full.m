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

function r = modexp(base, exp, modp)
    r = 1;
    base = mod(base, modp);
    while exp > 0
        if mod(exp, 2) == 1
            r = mod(r * base, modp);
        end
        base = mod(base * base, modp);
        exp = floor(exp / 2);
    end
end


function l = legendre_symbol(a, p)
    if ~isprime(p) || mod(p,2) == 0
        error('p must be an odd prime.');
    end

    a = mod(a, p);

    if a == 0
        l = 0;
    else
        r = mod(a^((p - 1) / 2), p);
        if r == 1
            l = 1;
        elseif r == p - 1
            l = -1;
        else
            l = 0;
        end
    end
end


function W = well_distribution(seq)
    N = length(seq);
    W = 0;
    for a = 1:N
        for b = 1:N
            t_max = floor((N - a) / b);
            for t = 0:t_max
                sum_w = 0;
                for j = 0:t
                    idx = a + j * b;
                    if idx <= N
                        sum_w = sum_w + seq(idx);
                    end
                end
                W = max(W, abs(sum_w));
            end
        end
    end
end



function C2 = compute_correlation_improved(E)
    N = length(E);
    z = zeros(N, N);
    for d1 = 0:N-2
        for d2 = d1+1:N-1
            M = N - max(d1, d2);
            sum_c = 0;
            for n = 1:M
                sum_c = sum_c + E(n + d1) * E(n + d2);
            end
            z(d1 + 1, d2 + 1) = abs(sum_c);
        end
    end
    C2 = max(z(:));
end

function Q2 = Q2_exact_true(E)
    N = length(E);
    Q2 = 0;

    % végigmegyünk minden (d1,d2) eltoláson
    for d1 = 0:N-1
        for d2 = 0:N-1
            if d1 == d2, continue; end

            % minden (a,b) paraméterre
            for a = 1:N
                for b = 1:N
                    t_max = floor((N - a - max(d1,d2)) / b);
                    if t_max < 0, continue; end

                    sum_q = 0;
                    for j = 0:t_max
                        idx1 = a + j*b + d1;
                        idx2 = a + j*b + d2;
                        if idx1 > N || idx2 > N, break; end
                        sum_q = sum_q + E(idx1) * E(idx2);
                    end

                    % maximum frissítése
                    if abs(sum_q) > Q2
                        Q2 = abs(sum_q);
                    end
                end
            end
        end
    end
end
