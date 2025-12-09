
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
