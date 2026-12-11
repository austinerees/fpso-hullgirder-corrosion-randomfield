function rs = hg_rng(seed)
%HG_RNG  Reproducible random stream: MATLAB RandStream (Mersenne twister) or, in GNU Octave, the
%  global generator re-seeded (returns []).
if exist('RandStream', 'class') == 8 || exist('RandStream', 'file') == 2 && ~exist('OCTAVE_VERSION', 'builtin')
    rs = RandStream('mt19937ar', 'Seed', seed);
else
    rand('twister', seed); randn('state', seed); rs = []; %#ok<RAND>
end
end
