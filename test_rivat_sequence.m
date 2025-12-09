


function Q2 = Q2_exact_true(E)
    N = length(E);
    Q2 = 0;
    for d1 = 0:N-1
        for d2 = d1:N-1  % csak d1 <= d2 eseteket nézünk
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
                    end
                    if abs(sum_q) > Q2
                        Q2 = abs(sum_q);
                        fprintf('New max Q2=%d at a=%d, b=%d, d1=%d, d2=%d, t=%d\\n', Q2, a, b, d1, d2, t_max);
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

function E = test_rivat_sequence()



    % Construction 4: Rivat--Sárközy type sequence
    % Define parameters
    p = 1009;
    f = @(n) mod(n.^2 + 1, p);  % Example: f(x) = x^2 + 1

    % Generate sequence
    E = zeros(1, p);
    for n = 1:p
        r = f(n);  % r_p(f(n))
        if r < p/2
            E(n) = 1;
        else
            E(n) = -1;
        end
    end

    % Compute pseudorandomness measures
    W = well_distribution(E);
    C2 = compute_correlation_improved(E);
    Q2 = Q2_exact_true(E);

    % Output results
    fprintf('Rivat--Sárközy Construction with p = %d\n', p);
    fprintf('W(E_N) = %d\n', W);
    fprintf('C_2(E_N) = %d\n', C2);
    fprintf('Q_2(E_N) = %d\n', Q2);
end
