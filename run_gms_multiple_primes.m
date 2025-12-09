function run_gms_multiple_primes()
    primes = [101, 307, 541, 761, 1009];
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
    fprintf(fid, '\\begin{tabular}{|c|c|c|c|}\n');
    fprintf(fid, '\\hline\n');
    fprintf(fid, '$p$ & $W(E_N)$ & $C_2(E_N)$ & $Q_2(E_N)$ \\\\\n');
    fprintf(fid, '\\hline\n');

    % Eredmények kiszámítása
    for i = 1:length(primes)
        p = primes(i);
        N = p - 1;
        E = zeros(1, N);
        for n = 1:N
            fn = mod(f(n), p);
            E(n) = legendre_symbol(fn, p);
        end

        W = well_distribution(E);
        C2 = compute_correlation_improved(E);
        Q2 = Q2_exact_true(E);

        fprintf(fid, '%d & %d & %d & %d \\\\\n', p, W, C2, Q2);
        fprintf(fid, '\\hline\n');
    end

    % LaTeX dokumentum vége
    fprintf(fid, '\\end{tabular}\n');
    fprintf(fid, '\\end{center}\n');
    fprintf(fid, '\\end{document}\n');

    fclose(fid);
    disp('Elkészült: gms_results.tex (önállóan fordítható pdflatex-szel).');
end