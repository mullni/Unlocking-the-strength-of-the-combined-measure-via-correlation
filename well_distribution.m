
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
