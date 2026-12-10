% verify_octave.m
% Weryfikacja obliczen Rusta w GNU Octave -> results/octave_compare.csv
% Uruchamiac z katalogu lab4 po `cargo run --release`:
%   octave --no-gui --quiet scripts/verify_octave.m
%
% Z results/verify wczytywane sa: macierz A (niezerowe elementy), wektor x,
% wynik H x oraz macierz H^2 (po dekompresji) obliczone w Ruscie. Octave liczy
% niezaleznie A*x oraz A*A (macierze rzadkie) i porownuje wyniki.

printf("=== Weryfikacja: Rust (H-macierze) vs GNU Octave ===\n\n");
ks = [2 3 4];
res = zeros(numel(ks), 6);

for idx = 1:numel(ks)
  k = ks(idx);
  n = 2^(3*k);
  d = dlmread(sprintf("results/verify/k%d_A.csv", k));
  A = sparse(d(:,1) + 1, d(:,2) + 1, d(:,3), n, n);
  d = dlmread(sprintf("results/verify/k%d_H2.csv", k));
  H2 = sparse(d(:,1) + 1, d(:,2) + 1, d(:,3), n, n);
  x  = dlmread(sprintf("results/verify/k%d_x.csv", k));
  hx = dlmread(sprintf("results/verify/k%d_Hx.csv", k));

  Ax = A * x;
  A2 = A * A;
  err_mv = sum((Ax - hx).^2);
  D = A2 - H2;
  err_mm = sum(sum(D .* D));
  rel_mm = sqrt(err_mm) / norm(A2, "fro");
  res(idx, :) = [k, n, nnz(A), err_mv, err_mm, rel_mm];
end

printf("%2s %6s %8s %16s %17s %10s\n", "k", "N", "nnz", "sum (Ax-Hx)^2", "||A^2-H^2||_F^2", "wzgl.");
for idx = 1:rows(res)
  printf("%2d %6d %8d %16.3e %17.3e %10.2e\n", res(idx,1), res(idx,2), res(idx,3), res(idx,4), res(idx,5), res(idx,6));
end

fid = fopen("results/octave_compare.csv", "w");
fprintf(fid, "k,n,nnz,matvec_err_sq,mult_err_fro_sq,mult_err_rel\n");
for idx = 1:rows(res)
  fprintf(fid, "%d,%d,%d,%.6e,%.6e,%.6e\n", res(idx,1), res(idx,2), res(idx,3), res(idx,4), res(idx,5), res(idx,6));
end
fclose(fid);
printf("\nZapisano: results/octave_compare.csv\n=== Koniec ===\n");
