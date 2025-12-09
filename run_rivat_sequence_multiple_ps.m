

function generate_rivat_results_latex()
    primes = [101, 307, 541, 761, 1009];
    results = zeros(length(primes), 4); % [p, W, C2, Q2]

    fprintf('\\begin{tabular}{|c|c|c|c|}\n');
    fprintf('\\hline\n');
    fprintf('$p$ & $W(E_N)$ & $C_2(E_N)$ & $Q_2(E_N)$ \\\\\n');
    fprintf('\\hline\n');

    for i = 1:length(primes)
        p = primes(i);
        E = rivat_sequence(p);
        W = well_distribution(E);
        C2 = compute_correlation_improved(E);
        Q2 = Q2_exact_true(E);
        results(i, :) = [W, C2, Q2];

        fprintf('%d & %d & %d & %d \\\\\n', p, W, C2, Q2);
        fprintf('\\hline\n');
    end

    fprintf('\\end{tabular}\n');
end

function E = rivat_sequence(p)
    f = @(n) mod(n.^2 + n + 1, p);  % f(x) = x^2+x+1
    E = zeros(1, p);
    for n = 1:p
        r = f(n);
        if r < p/2
            E(n) = 1;
        else
            E(n) = -1;
        end
    end
end

% --- Q2, C2, W függvények: használd a korábban megadott verziókat ---



function Q2 = Q2_exact_true(E)
    N = length(E);
    Q2 = 0;
    for d1 = 0:N-1
        for d2 = d1:N-1
            if d1 == d2
                continue; % Skip self-correlation
            end
            for a = 1:N
                for b = 1:N
                    t_max = floor((N - a - max(d1, d2)) / b);
                    sum_q = 0;
                    for j = 0:t_max
                        idx1 = a + j * b + d1;
                        idx2 = a + j * b + d2;
                        if idx1 > N || idx2 > N
                            break;
                        end
                        sum_q = sum_q + E(idx1) * E(idx2);
                        if abs(sum_q) > 1000
                            fprintf('a=%d, b=%d, d1=%d, d2=%d, sum_q=%d\n', a, b, d1, d2, sum_q);
                        end
                    end
                    if abs(sum_q) > Q2
                        Q2 = abs(sum_q);
                        fprintf('New max Q2=%d at a=%d, b=%d, d1=%d, d2=%d, t=%d\n', Q2, a, b, d1, d2, t_max);
                    end
                end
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


