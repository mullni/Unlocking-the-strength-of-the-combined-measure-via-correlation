function run_ms_overnight()
% Éjszakai futtatás egyetlen nagy prímre az M-S konstrukcióval
p = 307;
N = p - 1;

fprintf('=== Éjszakai futtatás indítása: p = %d (N = %d) ===\n', p, N);
fprintf('Várható futási idő: kb. 9.5 óra (az O(N^5) skálázódás alapján)\n');
tic;

E = zeros(1, N);
for n = 1:N
    E(n) = legendre_symbol(n, p);
end

% Másodrendű mértékek
W = well_distribution(E);
C2 = compute_correlation_improved(E);
Q2 = Q2_exact_true3(E);

% Harmadik rendű mértékek (ezek viszik el az időt)
C3 = compute_correlation_3(E);
Q3 = Q3_exact_true(E);

elapsed_time = toc;

fprintf('\n=== FUTÁS BEFEJEZŐDÖTT ===\n');
fprintf('Futási idő: %.2f másodperc (%.2f óra)\n', elapsed_time, elapsed_time/3600);
fprintf('Eredmények:\n');
fprintf('W  = %d\n', W);
fprintf('C2 = %d\n', C2);
fprintf('Q2 = %d\n', Q2);
fprintf('C3 = %d\n', C3);
fprintf('Q3 = %d\n', Q3);

% Eredmények mentése egy külön szövegfájlba, ha a MATLAB konzol törlődne
fid = fopen('overnight_p307_results.txt', 'w');
fprintf(fid, 'p = %d, N = %d\n', p, N);
fprintf(fid, 'Futasi ido: %.2f masodperc (%.2f ora)\n', elapsed_time, elapsed_time/3600);
fprintf(fid, 'W = %d, C2 = %d, Q2 = %d, C3 = %d, Q3 = %d\n', W, C2, Q2, C3, Q3);
fclose(fid);
end