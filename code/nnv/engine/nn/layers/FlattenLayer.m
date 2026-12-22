classdef FlattenLayer < handle
    % Flatten Layer object
    % Author: Dung Tran
    % Date: 6/9/2020
    % modified
    %   - author: Diego Manzanas Lopez
    %   - date: October 19 2022
    %   - notes: add support for onnx flatten into 2d layer
    
    properties
        Name = 'FlattenLayer';
        NumInputs = 1; % default
        InputNames = {'in'}; % default
        NumOutputs = 1; % default
        OutputNames = {'out'}; % default
        
        Type = ''; % type of flatten Layer, (from Matlab, or from Keras)
    end
    
    methods
        
        function obj = FlattenLayer(varargin)
            % @name: name of the layer
            % @NumInputs: number of inputs
            % @NumOutputs: number of outputs,
            % @InputNames: input names
            % @OutputNames: output names
            
            % author: Dung Tran
            % date:4/14/2020
            
            switch nargin
                
                case 5
                    name = varargin{1};
                    numInputs = varargin{2};
                    numOutputs = varargin{3};
                    inputNames = varargin{4};
                    outputNames = varargin{5};
                    
                case 1
                    name = varargin{1};
                    numInputs = 1;
                    numOutputs = 1;
                    inputNames = {'in'};
                    outputNames = {'out'};
                                        
                case 0
                    name = 'FlattenLayer';
                    numInputs = 1;
                    numOutputs = 1;
                    inputNames = {'in'};
                    outputNames = {'out'};
             
                otherwise
                    
                    error('Invalid number of input arguments, should be 0, 1, or 5');        
            end
            
            
            if ~ischar(name)
                error('Invalid name, should be a charracter array');
            end
            
            if numInputs < 1
                error('Invalid number of inputs');
            end
                       
            if numOutputs < 1
                error('Invalid number of outputs');
            end
            
            if ~iscell(inputNames)
                error('Invalid input names, should be a cell');
            end
            
            if ~iscell(outputNames)
                error('Invalid output names, should be a cell');
            end
            
            obj.Name = name;
            obj.NumInputs = numInputs;
            obj.NumOutputs = numOutputs;
            obj.InputNames = inputNames;
            obj.OutputNames = outputNames; 
                        
        end

        % change params to gpuArrays
        function obj = toGPU(obj)
            % nothing to change in here (no params)
        end

        % Change params precision
        function obj = changeParamsPrecision(obj, ~)
            % nothing to change in here (no params)
        end
            
    end
        
        
    methods
        
        % evaluate
        function flatten_im = evaluate(obj,image)
            %@image: an multi-channels image
            %@flatten_im: flatten image
            
            % author: Dung Tran
            % date: 6/9/2020
            % modified: added onnx flatten layer
            %       by: Neelanjana Pal
            % date: 6/25/2021
     
            n = size(image);
            
            if strcmp(obj.Type, 'nnet.keras.layer.FlattenCStyleLayer')
                
                if length(n) == 2
                    flatten_im = permute(image, [2 1]); % keras flatten layer
                    flatten_im = reshape(flatten_im, [1 n(1)*n(2)]);
                elseif length(n) == 3
                    flatten_im = permute(image, [3 2 1]); % keras flatten layer
                    flatten_im = reshape(flatten_im, [1 1 n(1)*n(2)*n(3)]);
                else
                    error('Invalid input.');
                end
                
            elseif strcmp(obj.Type, 'nnet.cnn.layer.FlattenLayer')        
                if length(n) == 2
                    flatten_im = reshape(image, [1 n(1)*n(2)]);
                elseif length(n) == 3
                    flatten_im = reshape(image, [1 1 n(1)*n(2)*n(3)]);
                elseif length(n) == 4
                    flatten_im = reshape(image, [1 1 1 n(1)*n(2)*n(3)*n(4)]);
                else
                    error('Invalid input.');
                end 
            elseif strcmp(obj.Type, 'nnet.onnx.layer.Flatten3dInto2dLayer') && length(n) <= 4
                flatten_im = FlattenLayer.flatten_volume(image);
            elseif strcmp(obj.Type, 'nnet.onnx.layer.FlattenLayer') || strcmp(obj.Type, 'nnet.onnx.layer.FlattenInto2dLayer') || strcmp(obj.Type, 'nnet.onnx.layer.Flatten3dInto2dLayer')
                % C-style flatten
                if length(n) == 2
                    image = permute(image,[2 1]);
                    flatten_im = reshape(image, [1 1 n(1)*n(2)]);
                elseif length(n) == 3
                    image = permute(image,[2 1 3]);
                    flatten_im = reshape(image, [1 1 n(1)*n(2)*n(3)]);
                elseif length(n) == 4
                    image = permute(image, [3 2 1 4]);
                    flatten_im = reshape(image, [1 1 n(1)*n(2)*n(3)*n(4)]);
                elseif length(n) == 5
                    % image = permute(image, [3 2 1 4 5]);
                    image = permute(image, [1, 5, 4, 3, 2]);
                    flatten_im = reshape(image, [1 1 n(1)*n(2)*n(3)*n(4)*n(5)]);
                else
                    disp(n);
                    fprintf("Invalid input image with size %d", length(n));
                    error('Invalid input image');
                end 
            else
                error('Unknown type of flatten layer');
            end
            
                
        end
    
        function flatten_im = evaluateSequence(obj, image)
            flatten_im = squeeze(image);
        end
    end
    
    methods % reachability method
        
        function outSet = reach_single_input(obj, in_set)
            % @in_set: input set
            % @outSet: output set
            
            if isa(in_set, 'ImageStar') || isa(in_set, 'ImageZono')
                N = in_set.height*in_set.width*in_set.numChannel;
                n = in_set.numPred;
                V(1, 1, :, in_set.numPred + 1) = zeros(N, 1, 'like', in_set.V);        
                for i=1:n+1
                    V(1, 1,:,i) = obj.evaluate(in_set.V(:,:,:,i));
                end
                outSet = ImageStar(V, in_set.C, in_set.d, in_set.pred_lb, in_set.pred_ub);

            elseif isa(in_set, "VolumeStar") % could also just return a Star set after flatten
                N = in_set.height*in_set.width*in_set.depth*in_set.numChannel;
                n = in_set.numPred;
                V(:, in_set.numPred + 1) = zeros(N, 1, 'like', in_set.V);        
                % The flatten types for images read a volume [H W D] with one
                % channel as an image [H W C]: another element order.
                if in_set.numChannel == 1 && in_set.depth > 1 && ...
                        any(strcmp(obj.Type, {'nnet.onnx.layer.FlattenInto2dLayer', 'nnet.onnx.layer.FlattenLayer'}))
                    error('FlattenLayer:volumeNeedsVolumeType', ...
                        ['The type %s flattens images. A volume with one channel ' ...
                        'needs nnet.onnx.layer.Flatten3dInto2dLayer.'], obj.Type);
                end
                for i=1:n+1
                    V(:,i) = obj.evaluate(in_set.V(:,:,:,:,i));
                end
                outSet = Star(V, in_set.C, in_set.d, in_set.pred_lb, in_set.pred_ub);
            else
                error('Invalid input set (ImageStar, ImageZono or VolumeStar)');
            end
            
        end
        
        % handle multiple inputs
        function S = reach_multipleInputs(obj, inputs, option)
            % @inputs: an array of ImageStars
            % @option: = 'parallel' or 'single'
            % @S: output ImageStar
            
            % author: Dung Tran
            % date: 1/6/2020
            
            n = length(inputs);
            if isa(inputs(1), 'ImageStar')
                S(n) = ImageStar;
            elseif isa(inputs(1), 'ImageZono')
                S(n) = ImageZono;
            elseif isa(inputs(1), 'VolumeStar')
                S(n) = Star; % convert to Star as we move to a 2D set
            elseif isa(inputs(1), 'Star')
                % Star is already flat — flatten is a no-op. Pass through.
                S = inputs;
                return;
            elseif isa(inputs(1), 'Zono')
                S = inputs;
                return;
            else
                error('Unknown input data set');
            end
          
            if strcmp(option, 'parallel')
                parfor i=1:n
                    S(i) = obj.reach_single_input(inputs(i));
                end
            elseif strcmp(option, 'single') || isempty(option)
                for i=1:n
                    S(i) = obj.reach_single_input(inputs(i));
                end
            else
                error('Unknown computation option, should be parallel or single');
            end
            
        end
        
        
        % reachability analysis with multiple inputs
        function IS = reach(varargin)
            % @in_image: an input imagestar
            % @image: output set
            % @option: = 'single' or 'parallel' 
            
            % author: Dung Tran
            % date: 6/9/2020
           
             
            switch nargin
                
                 case 7
                    obj = varargin{1};
                    in_images = varargin{2};
                    method = varargin{3};
                    option = varargin{4};
                
                case 6
                    obj = varargin{1};
                    in_images = varargin{2};
                    method = varargin{3};
                    option = varargin{4};
                
                case 5
                    obj = varargin{1};
                    in_images = varargin{2};
                    method = varargin{3};
                    option = varargin{4};
                
                case 4
                    obj = varargin{1};
                    in_images = varargin{2}; 
                    method = varargin{3};
                    option = varargin{4}; % computation option

                case 3
                    obj = varargin{1};
                    in_images = varargin{2}; % don't care the rest inputs
                    method = varargin{3};
                    option = [];
                otherwise
                    error('Invalid number of input arguments (should be 2, 3, 4, 5 or 6)');
            end
            
            if strcmp(method, 'approx-star') || strcmp(method, 'exact-star') || strcmp(method, 'abs-dom') || strcmp(method, 'approx-zono') || contains(method, "relax-star")
                IS = obj.reach_multipleInputs(in_images, option);
            else
                error('Unknown reachability method');
            end
  
        end
        
        function image = reach_single_input_Sequence(~, in_image)
            % @in_image: input imagestar
            % @image: output set
            
            if ~isa(in_image, 'ImageStar') && ~isa(in_image, 'ImageZono')
                error('Input set is not an ImageStar or ImageZono');
            end

            V(:,:,1,:) = squeeze(in_image.V);
            image = ImageStar(V, in_image.C, in_image.d, in_image.pred_lb, in_image.pred_ub);
            
        end
        
        % handle multiple inputs
        function S = reach_multipleInputs_Sequence(obj, inputs, option)
            % @inputs: an array of ImageStars
            % @option: = 'parallel' or 'single'
            % @S: output ImageStar

            n = length(inputs);
            if isa(inputs(1), 'ImageStar')
                S(n) = ImageStar;
            elseif isa(inputs(1), 'ImageZono')
                S(n) = ImageZono;
            else
                error('Unknown input data set');
            end
          
            if strcmp(option, 'parallel')
                parfor i=1:n
                    S(i) = obj.reach_single_input_Sequence(inputs(i));
                end
            elseif strcmp(option, 'single') || isempty(option)
                for i=1:n
                    S(i) = obj.reach_single_input_Sequence(inputs(i));
                end
            else
                error('Unknown computation option, should be parallel or single');
            end
            
        end
        
        function IS = reachSequence(varargin)
            % @in_image: an input imagestar
            % @image: output set
            % @option: = 'single' or 'parallel' 

            switch nargin
                
                 case 7
                    obj = varargin{1};
                    in_images = varargin{2};
                    method = varargin{3};
                    option = varargin{4};
                
                case 6
                    obj = varargin{1};
                    in_images = varargin{2};
                    method = varargin{3};
                    option = varargin{4};
                
                case 5
                    obj = varargin{1};
                    in_images = varargin{2};
                    method = varargin{3};
                    option = varargin{4};
                
                case 4
                    obj = varargin{1};
                    in_images = varargin{2}; 
                    method = varargin{3};
                    option = varargin{4}; % computation option

                case 3
                    obj = varargin{1};
                    in_images = varargin{2}; % don't care the rest inputs
                    method = varargin{3};
                    option = [];
                otherwise
                    error('Invalid number of input arguments (should be 2, 3, 4, 5 or 6)');
            end
            
            if strcmp(method, 'approx-star') || strcmp(method, 'exact-star') || strcmp(method, 'abs-dom') || strcmp(method, 'approx-zono') || contains(method, "relax-star")
                IS = obj.reach_multipleInputs_Sequence(in_images, option);
            else
                error('Unknown reachability method');
            end

        end
    
    end
    
    
    methods(Static)

        function flat = flatten_volume(volume)
            % C-style flatten of one volume [H W D C], the order of ONNX.
            % MATLAB drops a trailing dimension of size 1, so a volume with
            % one channel is an array [H W D]. It must not be read as an
            % image [H W C], which has another element order. The layer that
            % the importer creates (Flatten3dInto2dLayer) uses this order too.
            flat = reshape(permute(volume, [3 2 1 4]), 1, 1, []);
        end

        % parsing method
        
        function L = parse(layer)
            % @flatten_layer: 
            % @L: constructed layer
                        
            % author: Dung Tran
            % date: 4/14/2020
            % modified: added onnx flatten and sigmoid layers
            %       by: Neelanjana Pal
            % date: 6/25/2021
                      
            if ~isa(layer, 'nnet.keras.layer.FlattenCStyleLayer') && ~isa(layer, 'nnet.cnn.layer.FlattenLayer') ...
                    && ~isa(layer, 'nnet.onnx.layer.FlattenLayer') && ~isa(layer, 'nnet.onnx.layer.FlattenInto2dLayer') ...
                    && ~isa(layer, 'nnet.onnx.layer.Flatten3dInto2dLayer')
                error('Input is not a flatten layer');
            end
            
            L = FlattenLayer(layer.Name, layer.NumInputs, layer.NumOutputs, layer.InputNames, layer.OutputNames);
            L.Type = class(layer);
        end

    end
end

