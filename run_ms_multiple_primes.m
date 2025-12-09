function run_ms_multiple_primes()
    % Mauduit–Sárközy (M–S) konstrukció több prímre
    primes = [101, 307, 541, 761, 1009];

    % Megnyitjuk a LaTeX fájlt írásra
    fid = fopen('ms_results.tex', 'w');

    % LaTeX dokumentum eleje
    fprintf(fid, '\\documentclass[a4paper,12pt]{article}\n');
    fprintf(fid, '\\usepackage{geometry}\n');
    fprintf(fid, '\\geometry{margin=2.5cm}\n');
    fprintf(fid, '\\begin{document}\n');
    fprintf(fid, '\\section*{Results for Mauduit--S\\'ark\\\"ozy (M--S) Construction}\n');
    fprintf(fid, '\\begin{center}\n');
    fprintf(fid, '\\begin{tabular}{|c|c|c|c|}\n');
    fprintf(fid, '\\hline\n');
    fprintf(fid, '$p$ & $W(E_N)$ & $C_2(E_N)$ & $Q_2(E_N)$ \\\\\n');
    fprintf(fid, '\\hline\n');

    % Feldolgozás minden prímre
    for i = 1:length(primes)
        p = primes(i);
        N = p - 1;
        E = zeros(1, N);

        % E_N = (n/p) sorozat előállítása
        for n = 1:N
            E(n) = legendre_symbol(n, p);
        end

        % Pszeudorandomsági mértékek számítása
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
    disp('Elkészült: ms_results.tex (fordítható pdflatex-szel).');
end
