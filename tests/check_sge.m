function [center_error, peak_error] = check_sge()
% Compare the 44.1 kHz baseline using the authors' external sge.m on the path.
% See https://research.spa.aalto.fi/publications/papers/waspaa19-sge/
% The original functions require db(x) = 20 log10(abs(x)).
    assert(abs(db(2i) - 20*log10(2)) < 1e-10);
    centers = 31.25 * 2.^(0:9);
    grid = centers(1:9).' * 2.^linspace(0, 1, 500);
    z = exp(-2i*pi * [centers, grid(:).'] / 44100);
    center_error = zeros(1024, 1);
    peak_error = zeros(1024, 1);

    for preset = 0:1023
        target = 24 * (dec2bin(preset, 10) == '1') - 12;
        [b, a, gain] = sge(target.');
        h = gain;
        for k = 1:10
            h = h .* (b(1,k) + z.*(b(2,k) + z*b(3,k))) ...
                  ./ (a(1,k) + z.*(a(2,k) + z*a(3,k)));
        end
        response = 20 * log10(abs(h));
        assert(all(~isinf(response) & ~isnan(response)));
        center_error(preset+1) = max(abs(response(1:10) - target));
        spans = reshape(response(11:end), 9, 500);
        peak = center_error(preset+1);
        for j = 1:9
            if target(j) == target(j+1)
                peak = max(peak, max(abs(spans(j,:) - target(j))));
            end
        end
        peak_error(preset+1) = peak;
    end
    fprintf('Center max %.9f dB, peak %.9f dB, Fig. 3 %.9f dB\n', ...
            max(center_error), max(peak_error), peak_error(788));
    assert(abs(max(center_error) - 0.595203799) < 1e-6);
    assert(abs(max(peak_error) - 0.965574333) < 1e-6);
    assert(abs(peak_error(788) - 0.788766588) < 1e-6);
    folder = fileparts(mfilename('fullpath'));
    fixture = load(fullfile(folder, 'sge-44100.txt'), '-ascii');
    assert(isequal(size(fixture), [128, 8]));
    assert(max(abs(peak_error - reshape(fixture.', [], 1))) < 1e-6);
end
