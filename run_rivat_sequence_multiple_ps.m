function run_rivat_sequence_multiple_ps()
% Mauduit--Rivat--Sárközy konstrukció l=3 és időméréssel
primes = [37, 43, 67, 101, 151, 199];

fid = fopen('rivat_results.tex', 'w');

fprintf(fid, '\\documentclass[a4paper,12pt]{article}\n');
fprintf(fid, '\\usepackage{geometry}\n');
fprintf(fid, '\\geometry{margin=2.5cm}\n');
fprintf(fid, '\\begin{document}\n');
fprintf(fid, '\\section*{Results for Mauduit--Rivat--S\\''ark\\\"ozy Construction}\n');
fprintf(fid, '\\begin{center}\n');
fprintf(fid, '\\begin{tabular}{|c|c|c|c|c|c|c|}\n');
fprintf(fid, '\\hline\n');
fprintf(fid, '$p$ & $W(E_N)$ & $C_2(E_N)$ & $Q_2(E_N)$ & $C_3(E_N)$ & $Q_3(E_N)$ & Id\\H{o} (s) \\\\\n');
fprintf(fid, '\\hline\n');

for i = 1:length(primes)
    p = primes(i);

    fprintf('Feldolgozás (Rivat): p = %d (N = %d)... ', p, p);
    tic;

    E = rivat_sequence(p);

    W = well_distribution(E);
    C2 = compute_correlation_improved(E);
    Q2 = Q2_exact_true3(E);
    C3 = compute_correlation_3(E);
    Q3 = Q3_exact_true(E);

    elapsed_time = toc;
    fprintf('Kész! Futási idő: %.2f másodperc.\n', elapsed_time);
    % Kiíratás a konzolra, hogy azonnal lásd az eredményeket!
    fprintf('Eredmények: W=%d, C2=%d, Q2=%d, C3=%d, Q3=%d\n', W, C2, Q2, C3, Q3);

    fprintf(fid, '%d & %d & %d & %d & %d & %d & %.1fs \\\\\n', p, W, C2, Q2, C3, Q3, elapsed_time);
    fprintf(fid, '\\hline\n');
end

fprintf(fid, '\\end{tabular}\n');
fprintf(fid, '\\end{center}\n');
fprintf(fid, '\\end{document}\n');

fclose(fid);
disp('Elkészült: rivat_results.tex a C_3, Q_3 és futási időkkel!');
end

function E = rivat_sequence(p)
f = @(n) mod(n.^2 + n + 1, p);  % f(x) = x^2+x+1
E = zeros(1, p);
for n = 1:p
    r = f(n);
    if r < p/2
        E(n) = 1;
    else
        E(n) = -1;
    end
end
end