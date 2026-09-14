function run_gyps_multiple_primes()
% Gyarmati--Pethő--Sárközy (Gy-P-S) konstrukció l=3 és időméréssel
primes = [101, 151, 199];
lambda = 2;  % Primitív gyök modulo p

fid = fopen('gyps_results.tex', 'w');

fprintf(fid, '\\documentclass[a4paper,12pt]{article}\n');
fprintf(fid, '\\usepackage{geometry}\n');
fprintf(fid, '\\geometry{margin=2.5cm}\n');
fprintf(fid, '\\begin{document}\n');
fprintf(fid, '\\section*{Results for Gyarmati--Peth\\H{o}--S\\''ark\\\"ozy Construction}\n');
fprintf(fid, '\\begin{center}\n');
fprintf(fid, '\\begin{tabular}{|c|c|c|c|c|c|c|}\n');
fprintf(fid, '\\hline\n');
fprintf(fid, '$p$ & $W(E_N)$ & $C_2(E_N)$ & $Q_2(E_N)$ & $C_3(E_N)$ & $Q_3(E_N)$ & Id\\H{o} (s) \\\\\n');
fprintf(fid, '\\hline\n');

for i = 1:length(primes)
    p = primes(i);
    N = p - 1;

    fprintf('Feldolgozás (Gy-P-S): p = %d (N = %d)... ', p, N);
    tic;

    E = zeros(1, N);
    f = @(x) mod(x.^2 + 1, p);

    for n = 1:N
        lambda_n = modexp(lambda, n, p);
        val = mod(f(lambda_n), p);
        j = legendre_symbol(val, p);
        if j == 0
            j = 1;  % 0 cseréje 1-re
        end
        E(n) = j;
    end

    W = well_distribution(E);
    C2 = compute_correlation_improved(E);
    Q2 = Q2_exact_true3(E);
    C3 = compute_correlation_3(E);
    Q3 = Q3_exact_true(E);

    elapsed_time = toc;
   
    fprintf('Kész! Futási idő: %.2f másodperc.\n', elapsed_time);
    fprintf('Eredmények: W=%d, C2=%d, Q2=%d, C3=%d, Q3=%d\n', W, C2, Q2, C3, Q3);


    fprintf(fid, '%d & %d & %d & %d & %d & %d & %.1fs \\\\\n', p, W, C2, Q2, C3, Q3, elapsed_time);
    fprintf(fid, '\\hline\n');
end

fprintf(fid, '\\end{tabular}\n');
fprintf(fid, '\\end{center}\n');
fprintf(fid, '\\end{document}\n');

fclose(fid);
disp('Elkészült: gyps_results.tex a C_3, Q_3 és futási időkkel!');
end

% meg kell győződni róla, hogy a következő függvények is elérhetőek ugyanabban a mappában:
% modexp, legendre_symbol, jacobi, well_distribution, compute_correlation_improved, Q2_exact_true
