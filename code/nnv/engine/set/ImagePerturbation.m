classdef ImagePerturbation < handle
    % ImagePerturbation - an image under rotation, blur, a change of light or a patch
    %
    % A box around an image lets every pixel move on its own. Here all pixels move
    % together, with one number such as an angle, and a network is verified for
    % every value of that number.
    %
    %    p = ImagePerturbation.rotation(img, [-10 10]);
    %    [result, info] = p.verify(net, target);      % 1 robust, 0 not robust, 2 unknown
    %    disp(info.message)
    %
    % Create one with
    %    rotation(img, degrees)               turned about the center, counterclockwise
    %    translation(img, pixels, direction)  moved, by default to the right
    %    scaling(img, factors)                enlarged about the center
    %    gaussianBlur(img, sigma)             blurred evenly
    %    motionBlur(img, length)              blurred along a line
    %    brightness(img, added)               lighter or darker
    %    contrast(img, factors)               farther from the mean or nearer to it
    %    gamma(img, exponents)                every pixel to that power
    %    haze(img, density)                   mixed with one color
    %    blend(img, target)                   mixed with a second image
    %    occlusion(img, [height width])       a patch of any color at every position
    %
    % Name-value options of all of them
    %    'clip'       [low high], the range of a pixel, [0 1] by default. A pixel that
    %                 would leave it is set to its end. [] for no limit.
    %    'normalize'  {mean, std}, one number per channel, if the network takes
    %                 (img - mean) ./ std. The perturbation acts before.
    %
    % Images are height x width x channels. The set of a part [a, b] of the range is
    % an ImageStar. On that part each pixel is replaced by a line in the parameter
    % with an error that is bounded for every value, up to rounding:
    %
    %    |pixel(t) - (slope * s + center)| <= error,   s = -1 at a and 1 at b
    %
    % The first predicate variable is s, which all pixels share. The others are the
    % errors. The bound cuts the part into short intervals and bounds the derivative
    % of the pixel on each. One line per pixel is the idea of DeepG (Balunovic et
    % al., Certifying Geometric Robustness of Neural Networks, NeurIPS 2019).

    properties (SetAccess = private)
        Name              % the kind of perturbation
        Image             % the image without it
        Range = []        % [low high] of the parameter; [] for a patch
        Unit = ''         % the unit of the parameter
        Positions = []    % upper left corners [row column] of a patch, one per row
        PatchSize = []    % [height width] of a patch
        PatchValues = []  % [low high] of the color of a patch
        Clip              % [low high] of a pixel, or []
        Mean              % normalization, 1 x 1 x channels
        Std
    end

    properties (Access = private)
        images            % t -> the image before the clipping
        slopes            % (t, h) -> bounds of the derivative within h of t
        intervals         % (a, b) -> number of short intervals
        clips = true      % whether a pixel can leave the range of the image
        linear = false    % whether every pixel is a line in the parameter before the clipping
    end

    properties (Constant, Access = private)
        Rounding = 1e-11
    end

    methods (Static)

        function obj = rotation(img, degrees, varargin)
            % p = ImagePerturbation.rotation(img, [low high], options)
            % Pixels are interpolated between their four neighbours (bilinear).
            % 'fill': the color outside the image, 0 by default
            [obj, o] = ImagePerturbation.create('Rotation', img, degrees, ' degrees', varargin, struct('fill', 0));
            [r, c] = obj.grid();
            k = pi / 180;
            row = @(t) sin(k * t) * c + cos(k * t) * r;
            column = @(t) cos(k * t) * c - sin(k * t) * r;
            obj.motion(o.fill, @(t) deal(row(t), column(t), k * column(t), -k * row(t)), ...
                @(t, h) deal(hypot(r, c) * k^2, hypot(r, c) * k^2));
        end

        function obj = translation(img, pixels, varargin)
            % p = ImagePerturbation.translation(img, [low high], direction, options)
            % @direction: [rows columns] per pixel of the distance, [0 1] (to the
            %             right) by default; [1 0] moves the image down
            % 'fill': the color outside the image, 0 by default
            direction = [0 1];
            if ~isempty(varargin) && isnumeric(varargin{1})
                direction = double(varargin{1});
                varargin(1) = [];
            end
            if numel(direction) ~= 2 || any(~isfinite(direction)) || ~any(direction)
                error('The direction must be two numbers [rows columns], not both 0.');
            end
            [obj, o] = ImagePerturbation.create('Translation', img, pixels, ' pixels', varargin, struct('fill', 0));
            [r, c] = obj.grid();
            one = ones(size(r));
            obj.motion(o.fill, @(t) deal(r - t * direction(1), c - t * direction(2), -direction(1) * one, ...
                -direction(2) * one), @(t, h) deal(0 * r, 0 * r));
        end

        function obj = scaling(img, factors, varargin)
            % p = ImagePerturbation.scaling(img, [low high], options)
            % Above 1 the image grows, below 1 it shrinks and 'fill' surrounds it.
            % 'fill': the color outside the image, 0 by default
            [obj, o] = ImagePerturbation.create('Scaling', img, factors, '', varargin, struct('fill', 0));
            if obj.Range(1) <= 0
                error('The factors must be positive.');
            elseif obj.Range(1) < 0.01
                error('The factors must be at least 0.01, got %g.', obj.Range(1));
            end
            [r, c] = obj.grid();
            least = obj.Range(1) * (1 - 1e-9);
            obj.motion(o.fill, @(t) deal(r / t, c / t, -r / t^2, -c / t^2), ...
                @(t, h) deal(2 * abs(r) / max(t - h, least)^3, 2 * abs(c) / max(t - h, least)^3));
        end

        function obj = gaussianBlur(img, sigma, varargin)
            % p = ImagePerturbation.gaussianBlur(img, [low high], options)
            % @sigma: the width in pixels, 0 is no blur. The image is mirrored at its edges.
            % 'radius': the kernel reaches this many pixels to each side, by default
            %           three times the largest width
            [obj, o] = ImagePerturbation.create('GaussianBlur', img, sigma, '', varargin, struct('radius', []));
            if obj.Range(1) < 0
                error('The width of the blur must not be negative.');
            end
            k = o.radius;
            if isempty(k)
                k = max(1, ceil(3 * obj.Range(2)));
            end
            ImagePerturbation.checkInteger(k, 'radius', 1);
            [h, w, ~] = size(obj.Image);
            if k >= min(h, w)
                error('The kernel reaches %d pixels to each side, too far for an image of %d x %d. Pass a smaller ''radius''.', k, h, w);
            end
            level = (max(obj.Image(:)) + min(obj.Image(:))) / 2;     % the weights add up to 1, so it passes through
            padded = obj.Image([k+1:-1:2, 1:h, h-1:-1:h-k], [k+1:-1:2, 1:w, w-1:-1:w-k], :) - level;
            steps = abs(-k:k);
            obj.clips = false;
            original = obj.Image;
            obj.images = @(t) ImagePerturbation.blurred(original, padded, level, steps, t);
            obj.slopes = @(t, half) ImagePerturbation.blurSlopes(padded, steps, t, half);
        end

        function obj = motionBlur(img, len, varargin)
            % p = ImagePerturbation.motionBlur(img, len, options)
            % @len: the length of the line in pixels, an integer
            % 'angle': the direction of the line in degrees, counterclockwise from the
            %          horizontal, 0 by default
            % 'strength': [low high], from 0 for no blur to 1 for the average along the
            %          whole line, [0 1] by default
            ImagePerturbation.checkInteger(len, 'length', 1);
            [o, rest] = ImagePerturbation.options(varargin, struct('angle', 0, 'strength', [0 1]), true);
            img = ImagePerturbation.readImage(img);
            [h, w, ~] = size(img);
            padded = img([ones(1, len), 1:h, h * ones(1, len)], [ones(1, len), 1:w, w * ones(1, len)], :);
            [c, r] = meshgrid(len + (1:w), len + (1:h));
            average = 0;
            for s = (0:len-1) - (len - 1) / 2
                average = average + ImagePerturbation.bilinear(padded, r - sind(o.angle) * s, c + cosd(o.angle) * s) / len;
            end
            average = min(max(average, min(img(:))), max(img(:)));
            obj = ImagePerturbation.blend(img, average, o.strength, rest{:});
            obj.Name = 'MotionBlur';
        end

        function obj = brightness(img, added, varargin)
            % p = ImagePerturbation.brightness(img, [low high], options)
            % Adds a number to every pixel.
            obj = ImagePerturbation.create('Brightness', img, added, '', varargin, struct);
            one = ones(size(obj.Image));
            obj.linear = true;
            obj.images = @(t) obj.Image + t;
            obj.slopes = @(t, half) deal(one, one);
        end

        function obj = contrast(img, factors, varargin)
            % p = ImagePerturbation.contrast(img, [low high], options)
            % Multiplies the distance of every pixel from the mean of the image.
            obj = ImagePerturbation.create('Contrast', img, factors, '', varargin, struct);
            level = mean(obj.Image(:));
            obj.linear = true;
            obj.images = @(t) level + t * (obj.Image - level);
            obj.slopes = @(t, half) deal(obj.Image - level, obj.Image - level);
        end

        function obj = gamma(img, exponents, varargin)
            % p = ImagePerturbation.gamma(img, [low high], options)
            % Raises every pixel to a power: above 1 darker, below 1 lighter.
            obj = ImagePerturbation.create('Gamma', img, exponents, '', varargin, struct);
            if obj.Range(1) <= 0
                error('The exponents must be positive.');
            end
            if any(obj.Image(:) < 0)
                error('A gamma correction needs an image without negative pixels.');
            end
            logs = log(obj.Image + (obj.Image == 0));
            obj.images = @(t) obj.Image .^ t;
            % x^t * log(x) grows with t for every x. The share 1e-12 covers its rounding.
            slope = @(t) obj.Image .^ t .* logs;
            obj.slopes = @(t, half) deal(slope(max(t - half, 0)) - 1e-12 * abs(slope(max(t - half, 0))), ...
                slope(t + half) + 1e-12 * abs(slope(t + half)));
        end

        function obj = haze(img, density, varargin)
            % p = ImagePerturbation.haze(img, [low high], options)
            % @density: the share of the haze, from 0 for none to 1 for nothing else
            % 'color': one number or one per channel, 1 by default
            [o, rest] = ImagePerturbation.options(varargin, struct('color', 1), true);
            img = ImagePerturbation.readImage(img);
            if ~any(numel(o.color) == [1, size(img, 3)])
                error('The color must be one number or one per channel.');
            end
            obj = ImagePerturbation.blend(img, zeros(size(img)) + reshape(double(o.color), 1, 1, []), density, rest{:});
            obj.Name = 'Haze';
        end

        function obj = blend(img, target, varargin)
            % p = ImagePerturbation.blend(img, target, [low high], options)
            % (1 - t) * img + t * target for a strength t, [0 1] by default. Verifies any
            % change whose full strength you can compute: rain, a shadow, a watermark.
            % The images lie on a line, so the sets have no error.
            strength = [0 1];
            if ~isempty(varargin) && isnumeric(varargin{1})
                strength = varargin{1};
                varargin(1) = [];
            end
            obj = ImagePerturbation.create('Blend', img, strength, '', varargin, struct);
            target = ImagePerturbation.readImage(target);
            if ~isequal(size(target), size(obj.Image))
                error('The target must have the size of the image.');
            end
            obj.clips = obj.Range(1) < 0 || obj.Range(2) > 1 || (~isempty(obj.Clip) && ...
                (min(target(:)) < obj.Clip(1) || max(target(:)) > obj.Clip(2)));
            obj.linear = true;
            obj.images = @(t) (1 - t) * obj.Image + t * target;
            obj.slopes = @(t, half) deal(target - obj.Image, target - obj.Image);
        end

        function obj = occlusion(img, patch, varargin)
            % p = ImagePerturbation.occlusion(img, [height width], options)
            % A patch whose pixels take any color, at every position.
            % 'values': [low high] of the color, [0 1] by default, or one number, within 'clip'
            % 'stride': the step between two positions, 1 by default. The last row and
            %           the last column are always covered.
            % 'positions': upper left corners [row column], one per row, in place of all
            [obj, o] = ImagePerturbation.create('Occlusion', img, [], '', varargin, ...
                struct('values', [0 1], 'stride', 1, 'positions', []));
            [h, w, ~] = size(obj.Image);
            if numel(patch) ~= 2 || any(patch < 1) || any(patch ~= round(patch)) || patch(1) > h || patch(2) > w
                error('The patch must be [height width] in whole pixels and fit into the image.');
            end
            v = double(o.values);
            if ~any(numel(v) == [1 2]) || any(~isfinite(v)) || v(1) > v(end)
                error('The values must be one number or a range [low high].');
            end
            if ~isempty(obj.Clip) && (v(1) < obj.Clip(1) || v(end) > obj.Clip(2))
                error(['The patch takes values in [%g, %g], outside the clip range [%g, %g]. Pass ''values'' within it, ' ...
                    'the range of a pixel as ''clip'', or [] as ''clip''.'], v(1), v(end), obj.Clip(1), obj.Clip(2));
            end
            last = [h w] - double(reshape(patch, 1, 2)) + 1;
            if isempty(o.positions)
                ImagePerturbation.checkInteger(o.stride, 'stride', 1);
                [c, r] = meshgrid(unique([1:o.stride:last(2), last(2)]), unique([1:o.stride:last(1), last(1)]));
                o.positions = sortrows([r(:), c(:)]);
            end
            q = double(o.positions);
            if size(q, 2) ~= 2 || any(q(:) < 1) || any(q(:) ~= round(q(:))) || any(q(:, 1) > last(1)) || any(q(:, 2) > last(2))
                error('The positions must be rows [row column] that keep the patch inside the image.');
            end
            obj.PatchSize = double(reshape(patch, 1, 2));
            obj.PatchValues = [v(1), v(end)];
            obj.Positions = q;
        end
    end

    methods

        function img = apply(obj, value, color)
            % img = p.apply(value)            the perturbed image, as the network takes it
            % img = p.apply(position, color)  the image with a patch at [row column]
            if isempty(obj.Range)
                last = [size(obj.Image, 1), size(obj.Image, 2)] - obj.PatchSize + 1;
                if numel(value) ~= 2 || any(value(:)' ~= round(value(:)')) || any(value(:)' < 1) || any(value(:)' > last)
                    error('The position must be [row column] with the patch inside the image, up to [%d %d].', last(1), last(2));
                end
                img = obj.Image;
                img(value(1) + (0:obj.PatchSize(1)-1), value(2) + (0:obj.PatchSize(2)-1), :) = color;
            else
                img = obj.clipped(obj.images(double(value)));
            end
            img = obj.normalized(img);
        end

        function ends = cuts(obj, pieces)
            % ends = p.cuts(pieces): the ends of the pieces of p.sets(pieces)
            ImagePerturbation.checkInteger(pieces, 'number of pieces', 1);
            if diff(obj.Range) / pieces < 1e-3 * obj.narrowest()
                error('%d pieces are too many for a range that is %g wide.', pieces, diff(obj.Range));
            end
            ends = linspace(obj.Range(1), obj.Range(2), pieces + 1);
        end

        function S = sets(obj, pieces)
            % S = p.sets(pieces): ImageStars that together hold every perturbed image
            % @pieces: in how many parts the range is cut, 1 by default. More parts
            %          leave smaller errors. A patch has one set per position.
            if isempty(obj.Range)
                for i = size(obj.Positions, 1):-1:1
                    S(i) = obj.set(i);
                end
                return
            end
            if nargin < 2
                pieces = 1;
            end
            ends = obj.cuts(pieces);
            for i = pieces:-1:1
                S(i) = obj.set(ends(i), ends(i + 1));
            end
        end

        function S = set(obj, low, high)
            % S = p.set(low, high): an ImageStar with every image for a part of the range
            % S = p.set(i): with every image for a patch at position i
            if isempty(obj.Range)
                if ~isscalar(low) || ~any(low == 1:size(obj.Positions, 1))
                    error('The number of the position must be from 1 to %d.', size(obj.Positions, 1));
                end
                S = obj.patchSet(low);
                return
            end
            % The bounds of the derivatives hold only within the range.
            if nargin < 3 || ~isscalar(low) || ~isscalar(high) || ~(obj.Range(1) <= low && low < high && high <= obj.Range(2))
                error('A part must be low < high within the range [%g, %g] of the parameter.', obj.Range(1), obj.Range(2));
            elseif high - low < 1e-3 * obj.narrowest()
                error('The part [%.17g, %.17g] is too narrow for a set.', low, high);
            end
            count = obj.intervals(low, high);
            half = (high - low) / (2 * count) * (1 + 1e-9) + 1e-15 * max(abs(low), abs(high));
            len = (high - low) / 2;                              % the parameter is (low + high) / 2 + len * s
            s = ((1:count) - 0.5) * 2 / count - 1;
            first = obj.clipped(obj.images(low));
            last = obj.clipped(obj.images(high));

            n = numel(first);
            [value, least, most] = deal(zeros(n, count));
            moved = zeros(n, 1);
            for i = 1:count
                [v, a, b, near] = obj.interval((low + high) / 2 + len * s(i), half);
                value(:, i) = v(:); least(:, i) = a(:); most(:, i) = b(:);
                moved = max(moved, near(:));
            end
            % Two lines are tried: through the ends, and fitted to all intervals.
            lines = {(last(:) - first(:)) / 2, value * s' / max(s * s', 1e-300)};
            err = inf(n, 1);
            for i = 1:2
                a = lines{i};
                % Within an interval, the pixel minus the line moves by at most miss from its
                % value at the middle.
                rest = value - a * s;
                miss = max(abs(least * len - a), abs(most * len - a)) * (half / len);
                top = max(rest + miss, [], 2);
                bottom = min(rest - miss, [], 2);
                better = (top - bottom) / 2 < err;
                if i == 1
                    [slope, center] = deal(zeros(n, 1));
                end
                slope(better) = a(better);
                center(better) = (top(better) + bottom(better)) / 2;
                err(better) = (top(better) - bottom(better)) / 2;
            end
            err = err + moved;
            % A pixel on a line that the clipping nowhere or everywhere changes is known from its
            % two ends. Whether an end is clipped is decided up to the rounding of the images.
            if obj.linear
                exact = obj.straight(obj.images(low), obj.images(high));
                slope(exact) = (last(exact) - first(exact)) / 2;
                center(exact) = (last(exact) + first(exact)) / 2;
                err(exact) = 0;
            end
            % An error stays, however small, unless it is the rounding of the pixel itself: a
            % small deviation in 'normalize' would enlarge what is left out.
            err(err <= 8 * eps * max(abs(first(:)), abs(last(:)))) = 0;
            S = obj.star(center, slope, err);
        end

        function [result, info] = verify(obj, net, target, options)
            % [result, info] = p.verify(net, target, options)
            % Does the network keep its answer for every value of the parameter, or for
            % every position and color of a patch?
            %
            % @net: an NN, or a network that matlab2nnv converts
            % @target: the label that must keep the largest output, or the outputs that
            %          must not occur, as an array of HalfSpaces (one of them is enough)
            % @options: a struct, all fields optional
            %    reachOptions  as in NN.reach, 'approx-star' by default
            %    samples       perturbed images to try first, 200 by default; for a patch
            %                  the colors per position, 10 by default. 0 for none
            %    pieces        parts of the range to begin with, 4 by default
            %    maxPieces     how many sets may go through the network, 100 by default
            %
            % @result: 1 -> robust, 0 -> not robust, 2 -> unknown
            % @info: message    the result in words
            %        parameter  the value or the position that breaks the property
            %        image      that image
            %        open       parts [low high] of the range, or positions, without a
            %                   proof; everything else is proved
            %        numSets, time
            %
            % A part without a proof is halved and tried again. LPs on the output are
            % used only after three halvings, since shorter parts are cheaper.
            start = tic;
            if nargin < 4
                options = struct;
            end
            patch = isempty(obj.Range);
            defaults = struct('reachOptions', struct('reachMethod', 'approx-star'), 'samples', 200 - 190 * patch, ...
                'pieces', 4, 'maxPieces', 100);
            unknown = setdiff(fieldnames(options), fieldnames(defaults));
            if ~isempty(unknown)
                error('There is no option ''%s''. The options are: %s.', unknown{1}, strjoin(fieldnames(defaults)', ', '));
            end
            o = ImagePerturbation.merge(defaults, options);
            ImagePerturbation.checkInteger(o.samples, 'number of samples', 0);
            ImagePerturbation.checkInteger(o.maxPieces, 'maxPieces', 1);
            if ~isa(net, 'NN')
                net = matlab2nnv(net);
            end
            if patch
                probe = obj.apply(obj.Positions(1, :), obj.PatchValues(1));
            else
                probe = obj.apply(obj.Range(1));
            end
            [unsafe, about] = ImagePerturbation.property(target, numel(net.evaluate(probe)));
            info = struct('message', '', 'parameter', [], 'image', [], 'open', [], 'numSets', 0, 'time', 0);

            [t, img] = obj.search(net, unsafe, o.samples);
            if ~isempty(img)
                result = 0;
                info.parameter = t;
                info.image = img;
                if patch
                    info.message = sprintf('Not robust: a patch at row %d, column %d breaks the property', t);
                else
                    info.message = sprintf('Not robust: the image at %g%s breaks the property', t, obj.Unit);
                end
                info.time = toc(start);
                return
            end

            if patch
                open = false(size(obj.Positions, 1), 1);
                for i = 1:numel(open)
                    open(i) = ~ImagePerturbation.proves(net, obj.set(i), unsafe, o.reachOptions, true);
                end
                info.numSets = numel(open);
                info.open = obj.Positions(open, :);
                where = sprintf('for every one of %d positions', numel(open));
                left = sprintf('for %d of %d positions', sum(open), numel(open));
            else
                ends = obj.cuts(o.pieces);
                waiting = [ends(1:end-1); ends(2:end)]';
                tooShort = zeros(0, 2);
                whole = waiting(1, 2) - waiting(1, 1);
                while ~isempty(waiting) && info.numSets < o.maxPieces
                    part = waiting(1, :);                        % the longest parts come first
                    waiting(1, :) = [];
                    info.numSets = info.numSets + 1;
                    if ~ImagePerturbation.proves(net, obj.set(part(1), part(2)), unsafe, o.reachOptions, diff(part) < whole / 6)
                        if diff(part) / 2 < obj.narrowest()
                            tooShort = [tooShort; part]; %#ok<AGROW>
                        else
                            waiting = [waiting; part(1), mean(part); mean(part), part(2)]; %#ok<AGROW>
                        end
                    end
                end
                waiting = [waiting; tooShort];
                info.open = ImagePerturbation.joined(waiting);
                where = sprintf('for every value from %g to %g%s', obj.Range, obj.Unit);
                left = ['for ' strjoin(arrayfun(@(i) sprintf('%g to %g%s', info.open(i, :), obj.Unit), ...
                    1:min(3, size(info.open, 1)), 'UniformOutput', false), ', ')];
                if size(info.open, 1) > 3
                    left = [left ', ...'];
                end
            end
            if isempty(info.open)
                result = 1;
                info.message = ['Robust: ' about ', ' where];
            else
                result = 2;
                info.message = ['Unknown: no proof and no counterexample ' left];
            end
            info.time = toc(start);
        end
    end

    methods (Access = private)

        function width = narrowest(obj)
            % a shorter range is too close to the rounding of the parameter
            width = 1e-9 * max([1, abs(obj.Range)]);
        end

        function img = clipped(obj, img)
            % the image cut to the range of a pixel, if a pixel can leave it at all
            if obj.clips && ~isempty(obj.Clip)
                img = min(max(img, obj.Clip(1)), obj.Clip(2));
            end
        end

        function yes = straight(obj, first, last)
            % the pixels that move on one line from the first image to the last, both before the
            % clipping: they stay inside the range, or beyond the same end of it
            yes = true(size(first));
            if obj.clips && ~isempty(obj.Clip)
                tiny = 4 * eps * max(abs([first(:); last(:)]));
                low = min(first, last);
                high = max(first, last);
                yes = (low >= obj.Clip(1) - tiny & high <= obj.Clip(2) + tiny) | ...
                    high <= obj.Clip(1) + tiny | low >= obj.Clip(2) - tiny;
            end
        end

        function img = normalized(obj, img)
            % the image as the network takes it
            img = (img - obj.Mean) ./ obj.Std;
        end

        function [r, c] = grid(obj)
            % rows and columns of the pixels, from the center
            [h, w, ~] = size(obj.Image);
            [c, r] = meshgrid((0:w-1) - (w - 1) / 2, (0:h-1) - (h - 1) / 2);
        end

        function motion(obj, fill, points, bend)
            % Every pixel is read at a point that moves with the parameter.
            % @points: t -> [row, column, their derivatives], from the center
            % @bend: (t, h) -> bounds of the second derivatives
            if ~isscalar(fill) || (~isempty(obj.Clip) && (fill < obj.Clip(1) || fill > obj.Clip(2)))
                error('The fill must be one pixel value within the clip range.');
            end
            [h, w, ~] = size(obj.Image);
            shifted = obj.Image - fill;
            obj.clips = false;
            middle = [h + 1, w + 1] / 2;
            obj.images = @(t) ImagePerturbation.moved(shifted, points, middle, fill, t);
            obj.slopes = @(t, half) ImagePerturbation.motionSlopes(shifted, points, bend, middle, t, half);
            obj.intervals = @(a, b) ImagePerturbation.motionCount(points, a, b);
        end

        function [value, least, most, near] = interval(obj, t, half)
            % the image at t, and bounds of its derivative within half of t, both clipped.
            % @near: the largest error of the pixels that count as inside or as outside,
            %        although they may cross an end of the range by a rounding error
            value = obj.images(t);
            near = zeros(size(value));
            [least, most] = obj.slopes(t, half);
            if isempty(obj.Clip) || ~obj.clips
                return
            end
            % A pixel that stays outside does not move. One that may cross an end moves
            % as before or not at all. A pixel that starts at an end, such as a black
            % one, may cross it by rounding only.
            reach = max(abs(least), abs(most)) * half;
            low = value - reach;
            high = value + reach;
            tiny = obj.Rounding * (1 + abs(value));
            inside = low >= obj.Clip(1) - tiny & high <= obj.Clip(2) + tiny;
            outside = high <= obj.Clip(1) + tiny | low >= obj.Clip(2) - tiny;
            surely = (inside & low >= obj.Clip(1) & high <= obj.Clip(2)) | ...
                (~inside & outside & (high <= obj.Clip(1) | low >= obj.Clip(2)));
            near((inside | outside) & ~surely) = tiny((inside | outside) & ~surely);
            crossing = ~inside & ~outside;
            least(crossing) = min(least(crossing), 0);
            most(crossing) = max(most(crossing), 0);
            least(outside & ~inside) = 0;
            most(outside & ~inside) = 0;
            value = obj.clipped(value);
        end

        function S = star(obj, center, slope, err)
            % the ImageStar of the normalized pixels slope * s + center, each off by at most err.
            % Predicate variable 1 is s. Every pixel with an error has one more variable of its own.
            siz = size(obj.Image);
            siz(end+1:3) = 1;
            spread = reshape(repmat(obj.Std, siz(1), siz(2)), [], 1);
            level = reshape(repmat(obj.Mean, siz(1), siz(2)), [], 1);
            rows = reshape(find(err), [], 1);
            n = numel(rows) + 1;
            V = zeros(numel(center), n + 1);
            V(:, 1) = (center - level) ./ spread;
            V(:, 2) = slope ./ spread;
            V(sub2ind(size(V), rows, 2 + (1:numel(rows))')) = err(rows) ./ spread(rows);
            S = ImageStar(reshape(V, [siz, n + 1]), zeros(1, n), 0, -ones(n, 1), ones(n, 1));
        end

        function S = patchSet(obj, i)
            % an ImageStar with every image for a patch at position i. Outside the patch the two
            % images agree, so only the pixels of the patch become variables.
            low = obj.apply(obj.Positions(i, :), obj.PatchValues(1));
            high = obj.apply(obj.Positions(i, :), obj.PatchValues(2));
            siz = size(low);
            siz(end+1:3) = 1;
            rows = reshape(find(high(:) > low(:)), [], 1);
            n = max(numel(rows), 1);
            V = zeros(numel(low), n + 1);
            V(:, 1) = (low(:) + high(:)) / 2;
            V(sub2ind(size(V), rows, 1 + (1:numel(rows))')) = (high(rows) - low(rows)) / 2;
            S = ImageStar(reshape(V, [siz, n + 1]), zeros(1, n), 0, -ones(n, 1), ones(n, 1));
        end

        function [t, img] = search(obj, net, unsafe, samples)
            % the first perturbed image with an unsafe output
            t = [];
            img = [];
            if samples == 0
                return
            end
            if ~isempty(obj.Range)
                for t = linspace(obj.Range(1), obj.Range(2), samples)
                    img = obj.apply(t);
                    if ImagePerturbation.breaks(net, img, unsafe)
                        return
                    end
                end
            else
                siz = [obj.PatchSize, size(obj.Image, 3)];
                for i = 1:size(obj.Positions, 1)
                    t = obj.Positions(i, :);
                    for k = 1:samples
                        color = obj.PatchValues(1 + min(k - 1, 1));  % the two ends, then random mixtures
                        if k > 2
                            color = obj.PatchValues(1 + (rand(siz) > 0.5));
                            color = reshape(color, siz);
                        end
                        img = obj.apply(t, color);
                        if ImagePerturbation.breaks(net, img, unsafe)
                            return
                        end
                    end
                end
            end
            t = [];
            img = [];
        end
    end

    methods (Static, Access = private)

        function [obj, o] = create(name, img, range, unit, given, extra)
            % read the arguments that all perturbations share
            o = ImagePerturbation.options(given, ImagePerturbation.merge(struct('clip', [0 1], 'normalize', []), extra), false);
            obj = ImagePerturbation;
            obj.Name = name;
            obj.Unit = unit;
            obj.Image = ImagePerturbation.readImage(img);
            obj.intervals = @(a, b) 24;
            if ~strcmp(name, 'Occlusion')
                range = double(range);
                if numel(range) ~= 2 || any(~isfinite(range)) || range(1) >= range(2)
                    error('The range of the parameter must be [low high] with low < high.');
                end
                obj.Range = reshape(range, 1, 2);
                if max(abs(range)) > 1e6
                    error('The range of the parameter, [%g, %g], reaches beyond 1e6.', range(1), range(2));
                elseif range(2) - range(1) < obj.narrowest()
                    error(['The range of the parameter, [%.17g, %.17g], is narrower than %g. For one value, ' ...
                        'p.apply(value) of a wider range gives the image.'], range(1), range(2), obj.narrowest());
                end
            end
            if ~isempty(o.clip)
                o.clip = double(o.clip);
                if numel(o.clip) ~= 2 || ~(o.clip(1) < o.clip(2))
                    error('clip must be [low high] with low < high, or [] for no limit.');
                end
                lo = min(obj.Image(:));
                hi = max(obj.Image(:));
                if lo < o.clip(1) || hi > o.clip(2)
                    error(['The pixels lie in [%g, %g], outside the clip range [%g, %g]. Scale the image, ' ...
                        'or pass the range of its pixels, such as ''clip'', [0 255].'], lo, hi, o.clip(1), o.clip(2));
                end
            end
            obj.Clip = o.clip;
            channels = size(obj.Image, 3);
            obj.Mean = zeros(1, 1, channels);
            obj.Std = ones(1, 1, channels);
            if ~isempty(o.normalize)
                if ~iscell(o.normalize) || numel(o.normalize) ~= 2
                    error('normalize must be {mean, std}.');
                end
                m = double(o.normalize{1});
                s = double(o.normalize{2});
                if ~any(numel(m) == [1 channels]) || ~any(numel(s) == [1 channels]) || any(~isfinite([m(:); s(:)])) || any(s(:) <= 0)
                    error('normalize must be {mean, std} with one number per channel and positive deviations.');
                end
                obj.Mean(:) = m(:);
                obj.Std(:) = s(:);
            end
        end

        function img = readImage(img)
            % the image in double, or an error if its size or a pixel is not usable
            img = double(img);
            if isempty(img) || ndims(img) > 3 || any(~isfinite(img(:)))
                error('The image must be height x width x channels, with finite pixels.');
            end
        end

        function [o, rest] = options(given, defaults, keep)
            % name-value pairs; with keep, unknown ones are returned in rest
            o = defaults;
            rest = {};
            if mod(numel(given), 2)
                error('Options come in pairs: ''name'', value.');
            end
            for i = 1:2:numel(given)
                name = char(given{i});
                if isfield(defaults, name)
                    o.(name) = given{i + 1};
                elseif keep
                    rest = [rest, given(i:i+1)]; %#ok<AGROW>
                else
                    error('There is no option ''%s''. The options are: %s.', name, strjoin(fieldnames(defaults)', ', '));
                end
            end
        end

        function o = merge(o, given)
            % the struct o with the fields of the second one written over it
            names = fieldnames(given);
            for i = 1:numel(names)
                o.(names{i}) = given.(names{i});
            end
        end

        function checkInteger(value, name, least)
            % an error that names the argument, unless it is a whole number of at least `least`
            if ~isscalar(value) || ~isnumeric(value) || value ~= round(value) || value < least || isinf(value)
                error('The %s must be a whole number of at least %d.', name, least);
            end
        end

        % ----- moving the image

        function y = bilinear(img, r, c)
            % the image between its pixels at rows r and columns c, with 0 outside
            i = floor(r);
            j = floor(c);
            down = r - i;
            right = c - j;
            [f, i, j] = ImagePerturbation.framed(img, i, j);
            y = (ImagePerturbation.at(f, i, j) .* (1 - right) + ImagePerturbation.at(f, i, j + 1) .* right) .* (1 - down) ...
                + (ImagePerturbation.at(f, i + 1, j) .* (1 - right) + ImagePerturbation.at(f, i + 1, j + 1) .* right) .* down;
        end

        function [f, i, j] = framed(img, i, j)
            % the image in a frame of two zeros; a cell farther out is moved into the frame
            [h, w, c] = size(img);
            f = zeros(h + 4, w + 4, c);
            f(3:h+2, 3:w+2, :) = img;
            i = min(max(i, -1), h + 1) + 2;
            j = min(max(j, -1), w + 1) + 2;
        end

        function y = at(f, i, j)
            % the pixels of the framed image at rows i and columns j, in every channel
            [h, w, c] = size(f);
            y = reshape(f(i + (j - 1) * h + h * w * reshape(0:c-1, 1, 1, [])), [size(i), c]);
        end

        function y = moved(img, points, middle, fill, t)
            % the image read at the moving points for the parameter t
            [r, c, ~, ~] = points(t);        % deal needs all of its outputs
            y = ImagePerturbation.bilinear(img, r + middle(1), c + middle(2)) + fill;
        end

        function n = motionCount(points, a, b)
            % a point may cross a fifth of a pixel per interval
            speed = 0;
            for t = [a, (a + b) / 2, b]
                [~, ~, dr, dc] = points(t);
                speed = max([speed; abs(dr(:)); abs(dc(:))]);
            end
            n = min(max(ceil(5 * (b - a) * speed), 16), 512);
        end

        function [least, most] = motionSlopes(img, points, bend, middle, t, half)
            % The pixel is a bilinear function on each cell that its point may visit. The
            % derivative down the rows is linear in the column there, so its range comes
            % from the two ends of the columns, and the other way round.
            [r, c, dr, dc] = points(t);
            [br, bc] = bend(t, half);
            r = r + middle(1);
            c = c + middle(2);
            sr = (abs(dr) + br * half) * half + 1e-9;
            sc = (abs(dc) + bc * half) * half + 1e-9;
            r0 = r - sr; r1 = r + sr; c0 = c - sc; c1 = c + sc;
            i0 = floor(r0); i1 = floor(r1); j0 = floor(c0); j1 = floor(c1);
            [rowLo, colLo] = deal(inf([size(r), size(img, 3)]));
            [rowHi, colHi] = deal(-rowLo);
            for down = 0:max(max(i1 - i0))
                for right = 0:max(max(j1 - j0))
                    i = i0 + down;
                    j = j0 + right;
                    visited = repmat(i <= i1 & j <= j1, 1, 1, size(img, 3));
                    [f, a, b] = ImagePerturbation.framed(img, i, j);
                    p00 = ImagePerturbation.at(f, a, b); p01 = ImagePerturbation.at(f, a, b + 1);
                    p10 = ImagePerturbation.at(f, a + 1, b); p11 = ImagePerturbation.at(f, a + 1, b + 1);
                    for q = {c0 - j, c1 - j}
                        u = min(max(q{1}, 0), 1);
                        v = (p10 - p00) .* (1 - u) + (p11 - p01) .* u;
                        rowLo(visited) = min(rowLo(visited), v(visited));
                        rowHi(visited) = max(rowHi(visited), v(visited));
                    end
                    for q = {r0 - i, r1 - i}
                        u = min(max(q{1}, 0), 1);
                        v = (p01 - p00) .* (1 - u) + (p11 - p10) .* u;
                        colLo(visited) = min(colLo(visited), v(visited));
                        colHi(visited) = max(colHi(visited), v(visited));
                    end
                end
            end
            [a0, a1] = ImagePerturbation.product(rowLo, rowHi, dr - br * half, dr + br * half);
            [b0, b1] = ImagePerturbation.product(colLo, colHi, dc - bc * half, dc + bc * half);
            least = a0 + b0;
            most = a1 + b1;
        end

        function [lo, hi] = product(a0, a1, b0, b1)
            % the range of a * b for a in [a0, a1] and b in [b0, b1]
            q = {a0 .* b0, a0 .* b1, a1 .* b0, a1 .* b1};
            lo = min(min(q{1}, q{2}), min(q{3}, q{4}));
            hi = max(max(q{1}, q{2}), max(q{3}, q{4}));
        end

        % ----- blur

        function [g, d] = weights(steps, sigma)
            % exp(-k^2 / (2 sigma^2)) and its derivative in sigma
            s = max(sigma, 1e-3);          % below, every weight but the middle one is 0 in double
            g = exp(-steps.^2 / (2 * s^2));
            d = g .* steps.^2 / s^3;
        end

        function y = blurred(img, padded, level, steps, t)
            % the image blurred with the width t; a width of 0 leaves it as it is
            if t == 0
                y = img;
                return
            end
            g = ImagePerturbation.weights(steps, t);
            y = ImagePerturbation.filtered(padded, g / sum(g), g / sum(g)) + level;
        end

        function y = filtered(img, down, across)
            % the image filtered with one symmetric kernel down the rows and one across
            k = numel(down) - 1;
            y = zeros(size(img, 1) - k, size(img, 2) - k, size(img, 3));
            for i = 1:size(img, 3)
                y(:, :, i) = conv2(down(:), across(:)', img(:, :, i), 'valid');
            end
        end

        function [least, most] = blurSlopes(padded, steps, t, half)
            % bounds of the derivative of every pixel by the width, within half of t. They are the
            % derivative at t plus room for how far the weights and their derivatives can move.
            [g, d] = ImagePerturbation.weights(steps, t);
            w = g / sum(g);
            % quotient rule for w = g / sum(g)
            dw = (d - w * sum(d)) / sum(g);
            % ranges of the weights and of their derivatives within half of t
            low = max(t - half, 0);
            high = t + half;
            [g0, d0] = ImagePerturbation.weights(steps, low);
            [g1, d1] = ImagePerturbation.weights(steps, high);
            bottom = min(d0, d1);
            top = max(d0, d1);
            peak = steps / sqrt(3);        % d grows with sigma up to here and falls after it
            between = steps > 0 & peak >= low & peak <= high;
            top(between) = max(top(between), exp(-1.5) * 3 * sqrt(3) ./ steps(between));
            % g grows with sigma: the least weight has its own g smallest and the others largest,
            % and the largest weight the other way round
            w0 = g0 ./ (g0 + sum(g1) - g1);
            w1 = g1 ./ (g1 + sum(g0) - g0);
            lo = bottom - w1 * sum(top);
            hi = top - w0 * sum(bottom);
            farW = max(w1 - w, w - w0);
            farD = max(max(hi / sum(g0), hi / sum(g1)) - dw, dw - min(lo / sum(g0), lo / sum(g1)));

            f = @ImagePerturbation.filtered;
            middle = f(padded, dw, w) + f(padded, w, dw);
            a = abs(padded);
            room = f(a, farD, w1) + f(a, abs(dw), farW) + f(a, w1, farD) + f(a, farW, abs(dw)) + 1e-12;
            least = middle - room;
            most = middle + room;
        end

        % ----- the property

        function [unsafe, about] = property(target, outputs)
            % the unsafe outputs as an array of HalfSpaces, one of which is enough
            if isa(target, 'HalfSpace')
                unsafe = target;
                about = 'no perturbed image has an unsafe output';
                return
            end
            if ~isscalar(target) || target ~= round(target) || target < 1 || target > outputs
                error('The target must be a label from 1 to %d, or HalfSpaces with the unsafe outputs.', outputs);
            end
            % row i reads y(target) - y(i) <= 0: another label scores at least as high
            G = -eye(outputs);
            G(:, target) = 1;
            G(target, :) = [];
            unsafe = [];
            for i = 1:outputs - 1
                unsafe = [unsafe; HalfSpace(G(i, :), 0)]; %#ok<AGROW>
            end
            about = sprintf('every perturbed image has label %d', target);
        end

        function yes = breaks(net, img, unsafe)
            % whether the output for this image lies in one of the unsafe HalfSpaces
            y = double(reshape(net.evaluate(img), [], 1));
            yes = false;
            for i = 1:numel(unsafe)
                yes = yes || all(unsafe(i).G * y <= unsafe(i).g);
            end
        end

        function yes = proves(net, S, unsafe, reachOptions, useLP)
            % whether no output of the set is unsafe
            R = net.reach(S, reachOptions);
            yes = true;
            for i = 1:numel(R)
                out = R(i);
                if ~isa(out, 'Star')
                    out = out.toStar;
                end
                for k = 1:numel(unsafe)
                    % apart from one row of the HalfSpace, by the quick estimate
                    low = out.affineMap(double(unsafe(k).G), -double(unsafe(k).g)).estimateRanges();
                    yes = yes && any(low > 0);
                end
            end
            if ~yes && useLP
                yes = net.checkRobust(R, unsafe) == 1;
            end
        end

        function open = joined(parts)
            % parts of the range in order, with those that touch made one
            open = zeros(0, 2);
            parts = sortrows(parts);
            for i = 1:size(parts, 1)
                if ~isempty(open) && open(end, 2) >= parts(i, 1)
                    open(end, 2) = max(open(end, 2), parts(i, 2));
                else
                    open(end+1, :) = parts(i, :); %#ok<AGROW>
                end
            end
        end
    end
end
