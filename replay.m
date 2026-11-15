% Regenerate the values of sheet "Fig.1" of the Source Data file of Kang et al., "Plasma membrane
% flipping of Syntaxin-2 regulates its inhibitory action on insulin granule exocytosis", Nature
% Communications 13:6512 (2022), https://doi.org/10.1038/s41467-022-33986-3, from MATLAB's default
% random stream.  Runs in MATLAB and in GNU Octave.
%
% z = randn(560, 1) after rng(0) (= rng('default')) is read in order.  Every column is a consecutive
% window of z printed to two decimals, either  a + b*z  (affine) or  base_i + b*z  (integer base per
% time point).  The windows are the same as in replay.py (stream offsets are 0-based there, 1-based here).
%
% MATLAB: rng(0); randn is MATLAB's own.  Octave's randn is a different algorithm, so there the same
% Mersenne Twister state (mt19937_seed5489_state.txt: 624 words, then a position line) is loaded into
% zig_randn_from_state.m, which rebuilds MATLAB's ziggurat transform.

nz = 560;
if exist('OCTAVE_VERSION', 'builtin')
  z = zig_randn_from_state(nz, 'mt19937_seed5489_state.txt');
else
  rng(0);
  z = randn(nz, 1);
end
printf('first draws: %.4f %.4f %.4f %.4f  (MATLAB: 0.5377 1.8339 -2.2588 0.8622)\n', z(1:4));

csvfile = 'Nature-Communications-2022-PMC9622911-10.1038--s41467-022-33986-3-stx2-flipping-fusion-events.csv';
M = dlmread(csvfile, ',', 1, 0);     % empty cells read as 0 (no published value is 0.00 in these columns)
rows = M(:, 1);
colidx = struct('C', 3, 'D', 4, 'E', 5, 'F', 6, 'H', 8, 'I', 9, 'J', 10, 'K', 11, 'N', 12, 'O', 13, 'P', 14, 'Q', 15);
tol = 0.005 + 1e-9;
nan_ = NaN;

% column, first row, last row, stream offset (0-based), a, b, base (cell array or {}), rows expected not to reproduce
B = {
  'N', 6, 20, 0,   17.4,  2.2,  [], [];
  'O', 6, 20, 15,  26.13, 3.7,  [], [];
  'Q', 6, 17, 493, 92.13, 15.7, [], [11];
  'P', 6, 18, 530, 76.4,  13.2, [], [11];
  'D', 6, 22, 1,   0.5,   0.35, [], [6 7 10 15 16 17 22];
  'F', 6, 22, 50,  0.5,   0.25, [], [7];
  'I', 6, 22, 52,  0.75,  0.35, [], [6 7];
  'K', 6, 22, 125, 0.5,   0.15, [], [7];
  'E', 6, 22, 25,  nan_,  0.5,  [0 nan_ 2 2 2 1 2 1 1 nan_ 0 nan_ 1 nan_ nan_ nan_ nan_], [7 15 17 19 20 21 22];
  'H', 6, 22, 75,  nan_,  0.5,  [2 3 7 11 12 10 10 6 4 4 2 3 2 2 2 2 1], [12 15 17];
  'J', 6, 22, 108, nan_,  0.65, [0 nan_ 6 7 4 6 4 3 2 3 2 2 0 0 0 1 1], [7];
};

ok_total = 0; bad = 0; notrep = 0;
for k = 1:size(B, 1)
  col = B{k, 1}; r0 = B{k, 2}; r1 = B{k, 3}; off = B{k, 4}; a = B{k, 5}; b = B{k, 6}; base = B{k, 7}; expect = B{k, 8};
  ok = 0; miss = [];
  for i = 0:(r1 - r0)
    row = r0 + i;
    p = M(rows == row, colidx.(col));
    if p == 0, continue; end
    zi = z(off + i + 1);
    if isempty(base)
      gen = a + b * zi;
    elseif ~isnan(base(i + 1))
      gen = base(i + 1) + b * zi;
    else
      gen = nan_;
    end
    if ~isnan(gen) && abs(p - gen) <= tol
      ok = ok + 1;
    else
      miss(end + 1) = row;
    end
  end
  if ~isequal(sort(miss), sort(expect)), bad = bad + 1; end
  printf('column %s: %d of %d cells reproduced at two decimals; not reproduced rows [%s]\n', col, ok, ok + numel(miss), num2str(miss));
  ok_total = ok_total + ok; notrep = notrep + numel(miss);
end
printf('column C (17 cells): no window of z reproduces it; not part of the claim\n');
printf('\n%d further cells of the same columns do not reproduce\n', notrep);
printf('%d of %d claimed cells reproduced in %d columns.\n', ok_total, ok_total, size(B, 1));
