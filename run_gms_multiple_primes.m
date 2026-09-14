function run_gms_multiple_primes()
% GMS konstrukció l=3 és időméréssel
% Figyelem: a Q_3 O(N^5) komplexitása miatt kisebb prímeket használunk tesztre!
primes = [101, 151, 199];
f = @(x) x.^2 + x + 1;  % GMS konstrukció polinomja

% Megnyitjuk a LaTeX fájlt írásra
fid = fopen('gms_results.tex', 'w');

% LaTeX dokumentum eleje
fprintf(fid, '\\documentclass[a4paper,12pt]{article}\n');
fprintf(fid, '\\usepackage{geometry}\n');
fprintf(fid, '\\geometry{margin=2.5cm}\n');
fprintf(fid, '\\begin{document}\n');
fprintf(fid, '\\section*{Results for GMS Construction}\n');
fprintf(fid, '\\begin{center}\n');
fprintf(fid, '\\begin{tabular}{|c|c|c|c|c|c|c|}\n'); % 7 oszlop lett
fprintf(fid, '\\hline\n');
fprintf(fid, '$p$ & $W(E_N)$ & $C_2(E_N)$ & $Q_2(E_N)$ & $C_3(E_N)$ & $Q_3(E_N)$ & Id\\H{o} (s) \\\\\n');
fprintf(fid, '\\hline\n');

% Eredmények kiszámítása
for i = 1:length(primes)
    p = primes(i);
    N = p - 1;

    fprintf('Feldolgozás (GMS): p = %d (N = %d)... ', p, N);
    tic; % Mérés indítása

    E = zeros(1, N);
    for n = 1:N
        fn = mod(f(n), p);
        E(n) = legendre_symbol(fn, p);
    end

    W = well_distribution(E);
    C2 = compute_correlation_improved(E);
    Q2 = Q2_exact_true3(E);

    % l=3 mértékek hívása
    C3 = compute_correlation_3(E);
    Q3 = Q3_exact_true(E);

    elapsed_time = toc; % Mérés vége
    fprintf('Kész! Futási idő: %.2f másodperc.\n', elapsed_time);
    fprintf('Eredmények: W=%d, C2=%d, Q2=%d, C3=%d, Q3=%d\n', W, C2, Q2, C3, Q3);

    fprintf(fid, '%d & %d & %d & %d & %d & %d & %.1fs \\\\\n', p, W, C2, Q2, C3, Q3, elapsed_time);
    fprintf(fid, '\\hline\n');
end

% LaTeX dokumentum vége
fprintf(fid, '\\end{tabular}\n');
fprintf(fid, '\\end{center}\n');
fprintf(fid, '\\end{document}\n');

fclose(fid);
disp('Elkészült: gms_results.tex a C_3, Q_3 és futási időkkel!');
end