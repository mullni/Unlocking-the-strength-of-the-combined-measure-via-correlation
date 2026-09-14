function C3 = compute_correlation_3(E)
    N = length(E);
    max_val = 0;
    
    % Három eltolás: 0 <= d1 < d2 < d3 < N
    for d1 = 0:N-3
        for d2 = d1+1:N-2
            for d3 = d2+1:N-1
                % M a maximális hossza az indexelhetőségnek: n + d3 <= N
                M = N - d3;
                sum_c = 0;
                for n = 1:M
                    sum_c = sum_c + E(n + d1) * E(n + d2) * E(n + d3);
                end
                
                current_abs = abs(sum_c);
                if current_abs > max_val
                    max_val = current_abs;
                end
            end
        end
    end
    C3 = max_val;
end