function Q3 = Q3_exact_true(E)
    N = length(E);
    Q3 = 0;
    
    for d1 = 0:N-3
        for d2 = d1+1:N-2
            for d3 = d2+1:N-1
                for a = 1:N
                    for b = 1:N
                        t_max = floor((N - a - max([d1, d2, d3])) / b);
                        if t_max < 0
                            continue;
                        end
                        
                        sum_q = 0;
                        for j = 0:t_max
                            idx1 = a + j*b + d1;
                            idx2 = a + j*b + d2;
                            idx3 = a + j*b + d3;
                            
                            if idx1 > N || idx2 > N || idx3 > N
                                break;
                            end
                            
                            sum_q = sum_q + E(idx1) * E(idx2) * E(idx3);
                        end
                        
                        if abs(sum_q) > Q3
                            Q3 = abs(sum_q);
                        end
                    end
                end
            end
        end
    end
end