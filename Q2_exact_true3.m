function Q2 = Q2_exact_true(E)
    N = length(E);
    Q2 = 0;

    % végigmegyünk minden (d1,d2) eltoláson
    for d1 = 0:N-1
        for d2 = 0:N-1
            if d1 == d2
                continue; % különböző eltolás kell
            end

            % minden (a,b) paraméterre
            for a = 1:N
                for b = 1:N
                    t_max = floor((N - a - max(d1,d2)) / b);
                    if t_max < 0
                        continue;
                    end

                    sum_q = 0;
                    for j = 0:t_max
                        idx1 = a + j*b + d1;
                        idx2 = a + j*b + d2;
                        if idx1 > N || idx2 > N
                            break;
                        end
                        sum_q = sum_q + E(idx1) * E(idx2);
                    end

                    % maximum keresése
                    if abs(sum_q) > Q2
                        Q2 = abs(sum_q);
                    end
                end
            end
        end
    end
end

