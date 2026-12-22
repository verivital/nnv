classdef NN < handle
    % NN class encodes all type of neural networks supported in NNV
        %   This class is part of the refactoring plan for NNV executed at the
        %   end of 2022. This class generalizes previous constructors for
        %   neuralODEs, FFNNS, CNN, BNN, RNN,...
        %   In addition, we will add a property Connections, in order to support
        %   other type of DL models like residual or U networks.

    % Reachability analysis methods are developed for each individual layer
    
    % Author: Diego Manzanas Lopez
    % Date: 09/28/2022
    % Notes: Code is based on the previous CNN and FFNNS classes written by
    %             Dr. Hoang Dung Tran
    % This is a generalized class, created in the refactoring of NNV in 2023 (NNV 2.0)
    %    It supports FFNNS, CNN, SEGNET, BNN and RNN from previous NNV version

    % Update: Neelanjana Pal
    % Date: 07/07/2023
    
    properties
        
        Name = 'nn'; % name of the network
        Layers = {}; % An array of Layers, eg, Layers = [L1 L2 ...Ln]
        Connections = []; % A table specifying source and destination layers
        numLayers = 0; % number of Layers
        numNeurons = 0; % number of Neurons
        InputSize = 0; % number of Inputs
        OutputSize = 0; % number of Outputs
        
        % properties for reach set  and evaluation computation
        reachMethod = 'approx-star';    % reachable set computation scheme, default - 'approx-star'
        % SOUNDNESS [42]: true only when the last reach() was provably EXACT --
        % i.e. 'exact-star' was requested AND every layer's reach is exact
        % (affine / piecewise-linear / inert). An OVER-APPROXIMATE reach can
        % prove a property SAFE/robust definitively, but can NEVER certify it
        % UNSAFE/not-robust (the offending region may exist only in the
        % over-approximation). Only an exactReach run may promote unknown->
        % not-robust; see verify_robustness / verify_vnnlib / verify_safety.
        exactReach = false;
        relaxFactor = 0; % default - solve 100% LP optimization for finding bounds in 'approx-star' method
        reachOption = []; % parallel option, default - non-parallel computing
        numCores = 1; % number of cores (workers) using in computation
        reachSet = {};  % reachable set for each layers
        reachTime = []; % computation time for each layers
        features = {}; % outputs of each layer in an evaluation
        input_vals = {}; % input values to each layer (cell array of cells of layer input values)
        input_sets = {}; % input set values for each layer (cell array of cells of layer input sets)
        dis_opt = []; % display option = 'display' or []
        lp_solver = 'linprog'; % choose linprog as default LP solver for constructing reachable set user can choose 'glpk' or 'linprog' as an LP solver
        matlabnet = []; % the matlab network this NN was created from
        
        % To facilitate graph computation flow
        name2indx = []; % Match name to index in nnvLayers list
    end


    methods % main methods (constructor, evaluation, reach)
        
        % constructor
        function obj = NN(varargin)
            
            switch nargin
                % if connections undefined, assume NN is fullyconnected
                % No skipped connections, no multiple connections from any layer
                case 5
                    % parse inputs
                    Layers = varargin{1};
                    conns = varargin{2}; % connections
                    inputSize = varargin{3};
                    outputSize = varargin{4};
                    name = varargin{5};
                    nL = length(Layers); % number of Layers

                case 4
                    % parse inputs 
                    Layers = varargin{1};
                    if isa(varargin{2}, 'table')
                        conns = varargin{2};
                        inputSize = varargin{3};
                        outputSize = varargin{4};
                        name = 'nn';
                    else
                        conns = [];
                        inputSize = varargin{2};
                        outputSize = varargin{3};
                        name = varargin{4};
                    end
                    nL = length(Layers); % number of Layers

                case 2 % only layers and connections defined
                    Layers = varargin{1};
                    conns = varargin{2};
                    nL = length(Layers);
                    name = 'nn';
                    inputSize = 0;
                    outputSize = 0;

                case 1 % only layers, assume each layer is only connected to the next one
                    Layers = varargin{1};
                    nL = length(Layers);
                    conns = [];
                    name = 'nn';
                    inputSize = 0;
                    outputSize = 0;

                case 0
                    name = 'nn';
                    Layers = {};
                    conns = [];
                    nL = 0;
                    inputSize = 0;
                    outputSize = 0;

                otherwise
                    error('Invalid number of inputs, should be 0, 1, 2, 3 or 5');
            end

            % update object properties
            obj.Name = name;              % Name of the network
            obj.Layers = Layers;          % Layers in NN
            obj.Connections = conns;       % Connections in NN
            obj.numLayers = nL;           % number of layers
            obj.InputSize = inputSize;    % input size
            obj.OutputSize = outputSize;  % output size
                      
        end
        
        % Evaluation of a NN (test it, fix for neuralode with multiple outputs)
        function y = evaluate(obj, x)
            % Evaluate NN given an input sample
            % y = NN.evaluate(x)
            % @x: input vector x
            % @y: output vector y
            
            % Two options to exectute evaluation
            % 1) Connections are defined
            if ~isempty(obj.Connections)
                 y = obj.evaluate_withConns(x);
            % 2) No connections defined, execute each layer consecutively
            else
                y = obj.evaluate_noConns(x);
            end

        end

        function y = evaluateSequence(obj, x)
            % Evaluation of a NN (compute output of NN given an input)
            % @x: input vector x
            % @y: output vector y
            
            for i=1:height(obj.Connections)
                if i > 1
                    x = obj.input_vals{1,i}; % 
                end

                L = obj.Layers{i};
                y = L.evaluateSequence(x);
                % Keep it simple for now 
                if i < height(obj.Connections) % (Last number in destinations is the output)
                    obj.input_vals{1,i+1} = y; % store layer input 
                end
            end
        end
        
        % evaluate parallel
        function y = evaluate_parallel(obj, inputs)
            % @inputs: array of inputs
            % @y: output vector
            
            n = length(inputs);
            y = cell(1, n);
            
            if obj.numCores < 1
                error("Invalid number of Cores");
            elseif obj.numCores == 1
                for i=1:n
                    y{i} = obj.evaluate(inputs{i});
                end
            else
                obj.start_pool();
                parfor i=1:n
                    y{i} = obj.evaluate(inputs{i});
                end
            end
        end

        % Define the reachability function for any general NN (test it)
        function outputSet = reach(obj, inputSet, reachOptions)
            % inputSet: input set (type -> Star, ImageStar, Zono or ImageZono)   
            % reachOptions: reachability options for NN (type -> struct)
            %       Required Fields:
            %           reachMethod (string)
            %               select from {'approx-star','exact-star', 'abs-dom', approx-zono'}
            %       Optional Fields:
            %           numCores (int) -> default = 1
            %           relaxFactor (int) -> default = 0
            %           dis_opt ('display' or []), display options, use for debugging, default = [] (no display)
            %           lp_solver ('glpk', 'linprog') -> default = 'glpk'

            % Parse the inputs

            % Ensure input set is a valid type
            if ~isa(inputSet,"Star") && ~isa(inputSet,"ImageStar") && ~isa(inputSet, "VolumeStar")...
                    && ~isa(inputSet,"ImageZono") && ~isa(inputSet,"Zono") 
                error('Wrong input set type. Input set must be of type "Star", "ImageStar", "VolumeStar", "ImageZono", or "Zono"')
            end

            % Check validity of reachability method
            if exist("reachOptions",'var')
                reachOptions = validate_reach_options(obj, reachOptions);
            else
                reachOptions = struct; % empty options, run with default values
            end

            % Change if want to execute on GPU
            if isfield(reachOptions, 'device')
                if strcmp(reachOptions.device, 'gpu')
                    obj = obj.params2gpu;
                    inputSet = inputSet.changeDevice('gpu');
                end
            end

            % Process reachability options
            if ~isstruct(reachOptions)
                error("The reachability parameters must be specified as a struct.")
            else
                if isfield(reachOptions, 'reachMethod')
                    obj.reachMethod = reachOptions.reachMethod;
                end
                if isfield(reachOptions, 'numCores')
                    obj.numCores = reachOptions.numCores;
                else
                    obj.numCores = 1;
                end
                if isfield(reachOptions, 'relaxFactor')
                    obj.relaxFactor = reachOptions.relaxFactor;
                end
                if isfield(reachOptions, 'dis_opt')
                    obj.dis_opt = reachOptions.dis_opt; % use for debuging
                else
                    obj.dis_opt = [];
                end
                if isfield(reachOptions, 'lp_solver')
                    obj.lp_solver = reachOptions.lp_solver;
                end
            end

            % SOUNDNESS [42]: determine whether this reach is provably EXACT, and
            % warn ONCE if 'exact-star' was requested but the network contains a
            % layer that can only be over-approximated. The flag gates the
            % unknown->not-robust promotion in verify_robustness/_vnnlib/_safety.
            obj.exactReach = obj.compute_exact_reach_flag();

            % Parallel computation or single core?
            if  obj.numCores > 1
                obj.start_pool;                 % may downgrade numCores->1 if the pool can't start
                if obj.numCores > 1
                    obj.reachOption = 'parallel';
                end
            end

            % Debugging option
            if strcmp(obj.dis_opt, 'display')
                fprintf('\nPerform reachability analysis for the network %s \n', obj.Name);
            end

            % ensure NN parameters and input set share same precision
            inputSet = obj.consistentPrecision(inputSet); % change only input, this can be changed in the future
            
            % Perform reachability based on connections or assume no skip/sparse connections
            if isempty(obj.Connections)
                outputSet = obj.reach_noConns(inputSet);
            else 
                outputSet = obj.reach_withConns(inputSet);
            end

        end


        function outputSet = reachProb_ImageStar(obj, IS, reachOptions)


            pe = pyenv;
            py_dir = pe.Executable;


            if isa(IS, 'ImageStar')
                if isempty(IS.im_lb)
                    [LB, UB] = getRanges(IS);
                else
                    LB = IS.im_lb;
                    UB = IS.im_ub;
                end

            elseif isa(IS, 'Star')
                if isempty(IS.state_lb)
                    [LB, UB] = getBox(IS);
                else
                    LB = IS.state_lb;
                    UB = IS.state_ub;
                end

            else
                error('The input must be a Star or Image_Star object.');
            end

            if isfield(reachOptions, 'coverage')
                coverage = reachOptions.coverage;
            else
                coverage = 0.99;
            end
            if isfield(reachOptions, 'confidence')
                confidence = reachOptions.confidence;
            else
                confidence = 0.99;
            end
          
            if isfield(reachOptions, 'device')
                train_device = reachOptions.device;
            else
                train_device = 'gpu';
            end
            if isfield(reachOptions, 'epochs')
                train_epochs = reachOptions.epochs;
            else
                train_epochs = 50;
            end

            if isfield(reachOptions, 'train_lr')
                train_lr = reachOptions.train_lr;
            else
                train_lr = 0.01;
            end

            [N_dir , N , Ns] = CP_specification(coverage, confidence, numel(IS.im_lb) , train_device, 'single');


            SizeIn = size(LB);
            SizeOut = size(evaluate(obj, LB));
            height = SizeIn(1);
            width = SizeIn(2);

            
            if isfield(reachOptions, 'indices')
                indices = reachOptions.indices;
            else
                [J,I] = ndgrid(1:width,1:height);
                indices = [I(:), J(:)];
            end


            if isfield(reachOptions, 'mode')
                train_mode = reachOptions.mode;
            else
                train_mode = 'Linear';
            end

            if isfield(reachOptions, 'surrogate_dim')
                surrogate_dim = reachOptions.surrogate_dim;
            else
                surrogate_dim = [-1, -1];
            end

            if isfield(reachOptions, 'threshold_normal')
                threshold_normal = reachOptions.threshold_normal;
            else
                threshold_normal = 1e-5;
            end

            params = struct;
            params.epochs = train_epochs;
            params.lr = train_lr;
            params.trn_batch = floor(N_dir/3);
            params.dims = surrogate_dim;
            params.N_dir = N_dir;
            params.Nt = N;
            params.Ns = Ns;
            % params.files_dir = files_dir;
            params.threshold_normal = threshold_normal;
            params.guarantee = coverage;
            params.py_dir = py_dir;
            params.inputFormat = 'default';

            The_class = ProbReach_ImageStar(obj, LB, UB, indices, SizeOut, train_mode, params);

            outputSet = The_class.ProbReach();
            
        end
    

        function outputSet = reachSequence(obj, inputSet, reachOptions)
            % inputSet: input set (type -> Star, ImageStar, Zono or ImageZono)   
            % reachOptions: reachability options for NN (type -> struct)
            %       Required Fields:
            %           reachMethod (string)
            %               select from {'approx-star','exact-star', 'abs-dom', approx-zono'}
            %       Optional Fields:
            %           numCores (int) -> default = 1
            %           relaxFactor (int) -> default = 0
            %           dis_opt ('display' or []), display options, use for debugging, default = [] (no display)
            %           lp_solver ('glpk', 'linprog') -> default = 'glpk'

            % Parse the inputs

            % Ensure input set is a valid type
            if ~ isa(inputSet,"Star") && ~ isa(inputSet,"ImageStar") && ~ isa(inputSet,"ImageZono") && ~ isa(inputSet,"Zono") 
                error('Wrong input set type. Input set must be of type "Star", "ImageStar", "ImageZono", or "Zono"')
            end

            % Check validity of reachability method
            if exist("reachOptions",'var')
                reachOptions = validate_reach_options(obj, reachOptions);
            else
                reachOptions = struct; % empty options, run with default values
            end

            % Process reachability options
            if ~isstruct(reachOptions)
                error("The reachability parameters must be specified as a struct.")
            else
                if isfield(reachOptions, 'reachMethod')
                    obj.reachMethod = reachOptions.reachMethod;
                end
                if isfield(reachOptions, 'numCores')
                    obj.numCores = reachOptions.numCores;
                end
                if isfield(reachOptions, 'relaxFactor')
                    obj.relaxFactor = reachOptions.relaxFactor;
                end
                if isfield(reachOptions, 'dis_opt')
                    obj.dis_opt = reachOptions.dis_opt; % use for debuging
                end
                if isfield(reachOptions, 'lp_solver')
                    obj.lp_solver = reachOptions.lp_solver;
                end
            end

            % SOUNDNESS [42]: determine whether this reach is provably EXACT, and
            % warn ONCE if 'exact-star' was requested but the network contains a
            % layer that can only be over-approximated. The flag gates the
            % unknown->not-robust promotion in verify_robustness/_vnnlib/_safety.
            obj.exactReach = obj.compute_exact_reach_flag();

            % Parallel computation or single core?
            if  obj.numCores > 1
                obj.start_pool;                 % may downgrade numCores->1 if the pool can't start
                if obj.numCores > 1
                    obj.reachOption = 'parallel';
                end
            end

            % Debugging option
            if strcmp(obj.dis_opt, 'display')
                fprintf('\nPerform reachability analysis for the network %s \n', obj.Name);
            end
            
            outputSet = obj.reach_withConns(inputSet, 'sequence');
            
        end
    
    end
    
    
    methods % secondary methods (verification, safety, robustness...)
        
        % Verify a VNN-LIB specification
        function [result, X] = verify_vnnlib(obj, propertyFile, reachOptions, needReshape)
            
            arguments
                obj 
                propertyFile 
                reachOptions 
                needReshape = 0;
            end
            
            % Load specification to verify
            property = load_vnnlib(propertyFile);
            lb = property.lb;
            ub = property.ub;
            
            if isfield(reachOptions, 'single_average_input') && reachOptions.single_average_input
                if ~isa(lb, 'cell')
                    lb = (lb + ub)/2;
                    ub = lb;
                else
                    lb = (lb{1} + ub{1})/2;
                    ub = lb;
                end
            end
            
            if needReshape > 0.1
                % Format bounds into correct dimensions
                % (using code from run_vnncomp2024_instance.m)
                
                first_layer = obj.Layers(1, 1);
                inputSize = first_layer{1}.InputSize;
                if needReshape == 1
                    lb = permute(lb, [2 1 3]);
                    ub = permute(ub, [2 1 3]);
                elseif needReshape == 2
                    newSize = [inputSize(2) inputSize(1) inputSize(3:end)];
                    lb = reshape(lb, newSize);
                    lb = permute(lb, [2 1 3 4]);
                    ub = reshape(ub, newSize);
                    ub = permute(ub, [2 1 3 4]);
                else
                    error("Unsupported value for needReshape")
                end
            end
            
            % Create reachability parameters and options
            if contains(reachOptions.reachMethod, "zono")
                X = ImageZono(lb, ub);
            else
                X = ImageStar(lb, ub);
            end
            
            Y = obj.reach(X, reachOptions); % Seems to be working
            result = verify_specification(Y, property.prop); 

            % Modify in case of unknown and exact.
            % SOUNDNESS [42]: only a provably-EXACT reach may promote unknown ->
            % not-robust. If the network forced an over-approximation under
            % exact-star (obj.exactReach == false), keep the verdict UNKNOWN --
            % an over-approximation can prove safety but cannot certify a
            % counterexample.
            if result == 2
                if obj.exactReach
                    result = 0;
                end
            end
    
        end
        
        % SOUNDNESS [42]: is the just-configured reach provably EXACT?  True iff
        % 'exact-star' was requested AND every layer's reach is exact. Emits ONE
        % warning when exact-star is requested but cannot be honoured.
        function tf = compute_exact_reach_flag(obj)
            if ~contains(obj.reachMethod, "exact")
                tf = false;            % approx/zono never claim exactness
                return;
            end
            inexact = {};
            for i = 1:numel(obj.Layers)
                if ~obj.layer_reach_is_exact(obj.Layers{i})
                    inexact{end+1} = class(obj.Layers{i}); %#ok<AGROW>
                end
            end
            tf = isempty(inexact);
            if ~tf
                u = unique(inexact);
                warning('NNV:exactStarOverapprox', ...
                    ['exact-star requested but the network contains layer(s) with ' ...
                     'no exact reachability (%s); the reachable set is a SOUND ' ...
                     'OVER-APPROXIMATION. Robustness/safety CAN be proven, but a ' ...
                     '''not robust''/''unsafe'' result is reported as ''unknown'' ' ...
                     '(an over-approximation cannot certify a counterexample).'], ...
                    strjoin(u, ', '));
            end
        end

        % True iff layer L's reach is EXACT (not an over-approximation) under
        % exact-star: affine maps, piecewise-linear activations, and inert/
        % identity passthroughs. Every smooth-nonlinear / interval-bound layer
        % (Gelu, SiLU, Sigmoid, Tanh, intermediate Softmax, LayerNorm,
        % ElementwiseProduct/Division, DynamicMatmul, attention, ...) returns a
        % sound OVER-APPROXIMATION and is intentionally absent -- erring toward
        % "inexact" is sound (it only downgrades a not-robust verdict to unknown).
        function tf = layer_reach_is_exact(~, L)
            % Single-input affine maps and piecewise-linear activations only.
            % NOTE: the set-COMBINING layers (AdditionLayer, ConcatenationLayer,
            % DepthConcatenationLayer) are deliberately NOT here. Their reach
            % combines two operands via blkdiag of the predicate constraints
            % (Star.MinkowskiSum / Star.concatenate), which treats the operands'
            % predicates as INDEPENDENT. When both operands derive from the same
            % input but have diverged constraints -- the normal case for a
            % residual/branch-merge ReLU net under exact-star, where each branch's
            % ReLU split appends different rows to C/d -- that blkdiag is a sound
            % OVER-APPROXIMATION, not the exact dependent sum/concat. Marking them
            % exact would let the gate promote unknown->not-robust on an
            % over-approximation (a FALSE counterexample). Treat them as inexact.
            % Conservative: only layers whose exact-star reach is VERIFIED exact
            % (sound AND complete). NOTE: SignLayer is NOT here -- its exact-star
            % reach is unsound (returns a single point at +1, excluding the -1
            % branch; MC 3776/5000 violations on [-1,1]^2 -- a pre-existing
            % Sign.reach bug). MaxUnpooling2DLayer's exactness is unverified.
            % When in doubt, EXCLUDE: it only downgrades a not-robust verdict to
            % unknown (sound), never the reverse. ReLU/LeakyReLU/MaxPool were
            % MC-verified exact (their reach envelopes equal the true ranges).
            % Conv1DLayer is EXCLUDED: its reach_star_single_input rebuilds a box
            % ImageStar(lb,ub) from cached im_lb/im_ub (a strict over-approximation
            % that drops predicate correlations), and it defines no plain reach().
            % PixelClassificationLayer is EXCLUDED: its reach uses estimateRanges
            % (interval over-approximation) and returns a numeric class-index map,
            % not a Star. Both would mislabel an over-approximation as exact.
            exactAffinePWL = { ...
                'FullyConnectedLayer','Conv2DLayer','Conv3DLayer', ...
                'TransposedConv2DLayer','BatchNormalizationLayer','ElementwiseAffineLayer', ...
                'AveragePooling2DLayer','GlobalAveragePooling2DLayer','MaxPooling2DLayer', ...
                'FlattenLayer','ReshapeLayer', ...
                'ReluLayer','LeakyReluLayer', ...
                'ImageInputLayer','FeatureInputLayer','SequenceInputLayer', ...
                'Image3DInputLayer'};
            if any(strcmp(class(L), exactAffinePWL))
                tf = true;
            elseif isa(L, 'PlaceholderLayer')
                tf = ~L.isActiveOp();                       % inert (dropout/identity) is exact
            elseif isa(L, 'SoftmaxLayer')
                tf = isprop(L, 'IsFinalLayer') && L.IsFinalLayer;  % final softmax = identity
            elseif isa(L, 'KANLayer')
                tf = L.isPiecewiseAffine();                % order 1, no SiLU branch
            else
                tf = false;                                % unknown / nonlinear -> over-approx (sound)
            end
        end

        % Check robustness of output set given a target label
        function rb = checkRobust(obj, outputSet, target)
            % rb = checkRobust(~, outputSet, target)
            % 
            % @outputSet: the outputSet we need to check
            %
            % @target: the correct_id of the classified output or a halfspace defining the robustness specification
            % @rb: = 1 -> robust
            %      = 0 -> not robust
            %      = 2 -> unknown
            
            % Process set
            if ~isa(outputSet, "Star")
                nr = length(outputSet);
                R = Star;
                for s=1:nr
                    R(s) = outputSet(s).toStar;
                end
            else
                R = outputSet;
            end
            % Process robustness spec
            if ~isa(target, "HalfSpace")
                if isscalar(target)
                    target = obj.robustness_set(target, 'max');
                else
                    error("Target must be a HalfSpace (unsafe/not robust region) or as a scalar determining the output label target.")
                end
            end
            % Check robustness
            rb = verify_specification(R, target);

        end % end check robust
        
        % Verify robutness of a NN given an input set and target (id or HalfSpace)
        function result = verify_robustness(obj, inputSet, reachOptions, target)
            % Compute reachable set
            R = obj.reach(inputSet, reachOptions);
            % Check robustness
            result = obj.checkRobust(R, target);
            % Modify in case of unknown and exact.
            % SOUNDNESS [42]: only a provably-EXACT reach may promote unknown ->
            % not-robust. If the network forced an over-approximation under
            % exact-star (obj.exactReach == false), keep the verdict UNKNOWN --
            % an over-approximation can prove safety but cannot certify a
            % counterexample.
            if result == 2
                if obj.exactReach
                    result = 0;
                end
            end
        end
        
        % Classify input set (one or more label_id?)
        function label_id = classify(obj, inputValue, reachOptions)
            % label_id = classify(inputValue, reachOptions = 'default')
            % inputs
                % @inputValue: input to the NN, typically an image, or an imagestar 
                % reachOptions: 'default' means no reach parameters are
                    % chosen, to be used also when input is not a set
            % @label_id: output index of classified object
            % Assume the network outputs the largest output value

            % parse inputs
            switch nargin
                case 1
                    reachOptions = 'default';
                case 2
                otherwise
                    error('Invalid number of inputs, should be 1 or 2');
            end
            
            % Check if input is not a set, then proceed with classification
            if ~isa(inputValue, 'ImageStar') && ~isa(inputValue, 'Star') && ~isa(inputValue, 'Zono') && ~isa(inputValue, 'ImageZono')
                y = obj.evaluate(in_image);
                y = reshape(y, [obj.OutputSize, 1]);
                [~, label_id] = max(y); 
            else
                % For input sets, compute reach set and then classify
                if ~isstruct(reachOptions)
                    reachOptions.method = 'approx-star'; % default reachability method
                    reachOptions.numOfCores = 1;
                end
                RS = obj.reach(inputValue, reachOptions);
                % For now, we are converting the set to ImageStar and then
                % computing max values for classification
                n = length(RS);
                label_id = cell(n, 1);
                for i=1:n
                    rs = RS(i);
                    if isa(rs, 'Star') || isa(rs, 'Zono')
                        rs = rs.toImageStar(rs.dim, 1, 1);
                    elseif isa(rs, 'ImageZono')
                        rs = rs.toImageStar;
                    end
                    new_rs  = ImageStar.reshape(rs, [obj.OutputSize(1) 1 1]);                    
                    max_id = new_rs.get_localMax_index([1 1], [obj.OutputSize(1) 1], 1);
                    label_id{i} = max_id(:, 1);
                end
            end
        end  
        
        % Get robustness bound of a NN wrt to an input and disturbance value
        function robustness_bound = get_robustness_bound(varargin)
            % Find maximum robustness value, i.e., maximum disturbance bound
            % that the network is still robust to (iterative search)
            %
            % ---- Syntax ----
            %     [robustness_bound, t] = NN.get_robustness_bound(input_vec, init_dis_bound, tol, max_steps, lb_allowable, ub_allowable, un_robust_reg, reachOptions, n_samples);
            %
            % ---- Inputs ----
            % 1: @input_vec: input point
            % 2: @init_dis_bound: initial disturbance bound
            % 3: @dis_bound_step: a step to increase/decrease disturbance bound
            % 4: @max_steps: maximum number of steps for searching
            % 5: @lb_allowable: allowable lower bound of disturbed input:    lb_allowable(i) <= x'[i]
            % 6: @ub_allowable: allowable upper bound of disturbed output:    ub_allowable(i) >= x'[i] 
            %         x' is the disturbed vector by disturbance bound, |x' - x| <= dis_bound
            %         x'[i] >= lb_allowable, x'[i] <= ub_allowable[i]
            % 7: un_robust_region:  (halfspace(s))
            % 7: @reachOptions (see NN.reach)
            % 8: @n_samples: number of samples used to find counter examples
            % 
            % ---- Outputs ----
            % @robustness_bound: robustness bound w.r.t @input_vec
            %
            
            % author: Diego Manzanas Lopez
            % date: 02/14/2023
            
            switch nargin
                
                case 9
                    obj = varargin{1}; % NN object
                    input_vec = varargin{2}; % input vec
                    init_dis_bound = varargin{3}; % initial disturbance bound for searching
                    tolerance = varargin{4}; % tolerance (accuracy) for searching
                    max_steps = varargin{5}; % maximum searching steps
                    lb_allowable = varargin{6}; % allowable lower bound on disturbed inputs
                    ub_allowable = varargin{7}; % allowable upper bound on disturbed inputs
                    un_robust_reg = varargin{8}; % un-robust region 
                    reachOptions = varargin{9}; % reachability analysis options
                    
                case 7
                    obj = varargin{1}; % FFNNS object
                    input_vec = varargin{2}; % input vec
                    init_dis_bound = varargin{3}; % initial disturbance bound for searching
                    tolerance = varargin{4}; % tolerance (accuracy) for searching
                    max_steps = varargin{5}; % maximum searching steps
                    lb_allowable = []; % allowable lower bound on disturbed inputs
                    ub_allowable = []; % allowable upper bound on disturbed inputs
                    un_robust_reg = varargin{6}; % un-robust region 
                    reachOptions = varargin{7}; % reachability analysis method 
                    
                otherwise
                    error('Invalid number of input arguments (should be 6 or 8).');
            end
            
            % Check reach options
            if ~isstruct(reachOptions)
                error("Please define reachOptions. See NN.reach for indications.")
            elseif ~isfield(reachOptions, 'reachMethod')
                obj.reachMethod = 'approx-star'; % default
            else
                obj.reachMethod = reachOptions.reachMethod;
            end

            % Search for disturbance bound
            k = 1;
            b = init_dis_bound;
            bmax = 0;
            while (k < max_steps)
                % Create input set
                inputSet = obj.create_input_set(input_vec, b, lb_allowable, ub_allowable);
                % Reach set
                outputSet = obj.reach(inputSet, reachOptions);
                % Check robustness
                robust = obj.checkRobust(outputSet, un_robust_reg);

                if robust == 1
                    bmax = b;
                    b = b + tolerance;
                else
                    b = b - tolerance;
                    if b == bmax || b <= 0
                        break; % finish function here
                    end
                end
                k = k + 1;
            end

            % Return result
            if k == max_steps
                if bmax == 0
                    robustness_bound = [];
                else
                    disp("Bound search stopped at kmax, but it is not guaranteed that max bound is found. Try incrementing " + ...
                        "the number of steps to search for maximal distrubance bound");
                    robustness_bound = bmax;
                end
            else
                if bmax == 0
                    robustness_bound = [];
                else
                    robustness_bound = bmax;
                end
            end
            
        end
        
        % Check safety of NN and generate counter examples
        function [result, counter_inputs] = verify_safety(obj, I, U, reachOptions, n_samples)
            %
            % ---- Syntax ----
            % [result, counter_inputs] = NN.verify_safety(I, U, reachOptions, n_samples)
            %
            % ---- Inputs ----
            % 1: @I: input set, need to be a star set
            % 2: @U: unsafe region, a set of HalfSpaces
            % 3: @reachOptions: = 'star' -> compute reach set using stars
            % 4: @n_samples : number of simulations used for falsification if using over-approximate reachability analysis
            % note: n_samples = 0 -> do not do falsification
            %
            % ---- Outputs ----
            % @result: = 1 -> safe, = 0 -> unsafe, = 2 -> uncertain 
            % @counter_inputs
            
            % author: Diego Manzanas 
            % date: 02/10/2023
            
            % Ensure unsafe region is defined            
            if isempty(U)
                error('Please specify unsafe region using Half-space class');
            end
            
            % performing reachability analysis
            R = obj.reach(I, reachOptions);        
                      
            % censure correct set format for checking safety
            n = length(R);
            m = length(U);
            if ~isa(R, 'Star')
                R1 = Star;
                for i=1:n
                    R1(i) = R(i).toStar; % transform to star sets
                end
            else
                R1 = R;
            end
            
            % Possible counter inputs
            violate_inputs = [];

            % Check for possible safety violation
            if isfield(reachOptions, 'numCores')
                if reachOptions.numCores > 1
                    parfor i=1:n
                        for j=1:m
                            S = R1(i).intersectHalfSpace(U(j).G, U(j).g);
                            if ~isempty(S) && strcmp(method, 'exact-star')
                                I1 = Star(I.V, S.C, S.d); % violate input set
                                violate_inputs = [violate_inputs I1];
                            else
                                violate_inputs = [violate_inputs S];
                            end
    
                        end
                    end
                end
            else
                for i=1:n
                    for j=1:m
                        S = R1(i).intersectHalfSpace(U(j).G, U(j).g);
                        if ~isempty(S) && strcmp(reachOptions.reachMethod, 'exact-star')
                            I1 = Star(I.V, S.C, S.d); % violate input set
                            violate_inputs = [violate_inputs I1];
                        else
                            violate_inputs = [violate_inputs S];
                        end
                    end
                end
            end
            
            % Generate counter examples of approx method, otherwise return unsafe input regions
            if isempty(violate_inputs)
                result = 1;
                counter_inputs = [];
            else
                % SOUNDNESS [42]: a definitive 'unsafe' (result 0) from the
                % reach set itself is valid ONLY when the reach was provably
                % EXACT. If exact-star was degraded to an over-approximation,
                % fall through to falsification -- a sampled concrete
                % counterexample is still a sound 'unsafe', but the
                % over-approximate intersection alone is not.
                if strcmp(reachOptions.reachMethod, 'exact-star') && obj.exactReach
                    result = 0;
                    counter_inputs = violate_inputs; % exact-method return complete counter input set
                else
                    if n_samples == 0
                        result = 2;
                        counter_inputs = [];
                    else
                        counter_inputs = obj.falsify(I, U, n_samples);
                        if isempty(counter_inputs)
                            result = 2;
                        else
                            result = 0;
                        end
                    end
                end
            end
        end
        
        % Generate falsification traces given a property, NN and input set
        function counter_inputs = falsify(obj, I, U, n_samples)
            %
            % ---- Syntax ----
            % counter_inputs = NN.falsify(I, U, n_samples)
            %
            % ---- Inputs ----
            % I = input set
            % U: unsafe region (HalfSpace)
            % n_samples: numer of samples used for falsification
            % 

            % init output var
            counter_inputs = [];

            % check U is properly defined
            if ~isa(U, "HalfSpace")
                error('Unsafe region (U) is not a HalfSpace.')
            end

            % Check input set
            if ~isa(I, "ImageZono") && ~isa(I, "ImageStar") && ~isa(I, "Star") && ~isa(I, "Zono") && ~isa(I, "Box")
                error("Input set (I) must be a ImageZono, ImageStar, Star, Zono or Box.")
            end

            % Transform to Star to generate samples (could also implement sample methods there in the future, it may be faster)
            if isa(I, "ImageZono")
                I_star = cell(1, length(I));
                for i=1:length(I)
                    I_star{i} = I(i).toImageStar;
                end
                I = I_star{1}; % Use first element for sampling
            elseif isa(I, "Zono")
                I_star = cell(1, length(I));
                for i=1:length(I)
                    I_star{i} = I(i).toStar;
                end
                I = I_star{1}; % Use first element for sampling
            end
            
            % Begin falsification atempts
            % Check n_samples
             if n_samples < 1
                error('Invalid number of samples. n_samples > 0');
            end
            % Generate sample inputs
            V = I.sample(n_samples);
            n = size(V, 2); % number of samples 
            m = length(U); % number of HalfSpaces (unsafe/not robust regions)
            % Evaluate and add to solution if it reaches the unsafe region U
            for i=1:n
                y = obj.evaluate(V(:, i));
                for j=1:m
                    if U(j).contains(y)
                        counter_inputs = [counter_inputs V(:, i)];
                        break
                    end
                end
            end
        end

    end % end verification methods


    methods % specific NN methods (sequence, classification, semantic seg...)
        
        % verify robustness of semantic segmentation tasks (CAV2021)
        function [riou, rv, rs, n_rb, n_mis, n_unk, n_att, ver_rs, eval_seg_ims] = verify_segmentation(obj, in_images, ground_truths, reachOptions)
            % 
            % --- Syntax ----
            % [riou, rv, rs, n_rb, n_mis, n_unk, n_att, ver_rs, eval_seg_ims] = verify(obj, in_images, ground_truths, reachOptions)
            %
            % ---- Inputs ----
            % @in_images: an array of input set(s)
            % @ground_truths: an array of ground truth images (input images without attack)
            % @reachOptions: reachability parameters
            %
            % ---- Outputs ----
            % @riou: robust iou
            % @rv: robustness value (percentage of correctly classified pixels)
            % @rs: robustness sensitivity (ratio of (misclassified + unknown pixels)/attacked pixels)
            % @n_rb: number of robust pixels
            % @n_mis: number of misclassified pixels
            % @n_unk: number of unknown pixels
            % @n_att: number of attacked pixels
            % @ver_rs: verified output reachable set, used for plot
            % @eval_seg_ims: evaluated output labels, used for plot
            
            % Process inputs
            n1 = length(ground_truths);
            n2 = length(in_images);
            if n1 ~= n2 || n1 ~= 1
                error("Inputs must be one image as input (ImageStar) and a 1x1 cell containing ground truth labels");
            end
            
            % Initialize output variables
            riou = zeros(1,n1);
            rv = zeros(1, n1);
            rs = zeros(1, n1);
            n_rb = zeros(1, n1);
            n_mis = zeros(1, n1);
            n_unk = zeros(1, n1);
            n_att = zeros(1, n1);
            ver_rs = cell(1, n1);
                       
            % compute reachable set
            obj.reach(in_images, reachOptions);
            Rout = obj.reachSet{end-1}; % reachset prior to output layer
            
            % compute ground truth output segmentation image
            eval_seg_ims = obj.evaluate_parallel(ground_truths);
            
            % compute number of correctly classified pixels
            if obj.OutputSize == 0 % unspecified
                outS = obj.Layers{end}.OutputSize;
                n_pixels = outS(1) * outS(2);
            else % specfied when defining NN
                n_pixels = obj.OutputSize(1) * obj.OutputSize(2);
            end
                        
            % obtain verify rearch set
            % 'unknown': the label of the pixel is unknown, may be correct may be not
            % 'misclass': the label of the pixel is misclassified 
            
            % we introduce 2 more classes for the reachable set
            % 1) unknown class
            % 2) misclassification class
            numClasses = length(obj.Layers{end}.Classes);
                      
            if obj.numCores > 1
                parfor i=1:n1

                    gr_seg_im = eval_seg_ims{i};
                    pc_rs = obj.getPixelClassReachSet(Rout, i);
                    [h, w] = size(pc_rs);
                    ver_im = zeros(h, w);
                    n_mis_ct = 0;
                    n_unk_ct = 0;                  
                    n_att(i) = in_images(i).getNumAttackedPixels; 

                    for j=1:h
                        for k=1:w
                            pc = pc_rs{j, k};
                            if size(pc, 1) == 1
                                if pc == gr_seg_im(j,k)
                                    ver_im(j,k) = pc; %(robust pixel)
                                else
                                    ver_im(j,k) = numClasses; % misclass (unrobust pixel)
                                    n_mis_ct = n_mis_ct + 1;
                                end
                            else
                                c = (pc == gr_seg_im(j, k));
                                if sum(c) ~= 0
                                    n_unk_ct = n_unk_ct + 1;
                                    ver_im(j,k) = numClasses - 1; % unknown pixel
                                else
                                    ver_im(j,k) = numClasses; % unrobust pixel
                                    n_mis_ct = n_mis_ct + 1;
                                end
                                
                            end
      
                        end
                    end                
                    ver_rs{i} = ver_im;
                    n_mis(i) = n_mis_ct;
                    n_unk(i) = n_unk_ct;
                    n_rb_ct = n_pixels - n_mis_ct - n_unk_ct;
                    n_rb(i) = n_rb_ct;
                    iou = jaccard(gr_seg_im, ver_im);
                    iou = iou(~isnan(iou));
                    riou(i) = sum(iou)/length(iou);
                    rv(i) = n_rb_ct/n_pixels;
                    rs(i) = (n_mis_ct + n_unk_ct)/n_att(i);
                end
            else
                 for i=1:n1

                    gr_seg_im = eval_seg_ims{i};
                    pc_rs = obj.getPixelClassReachSet(Rout, i);
                    [h, w] = size(pc_rs);
                    ver_im = zeros(h, w);
                    n_mis_ct = 0;
                    n_unk_ct = 0;                  
                    n_att(i) = in_images(i).getNumAttackedPixels;

                    for j=1:h
                        for k=1:w
                            pc = pc_rs{j, k};
                            if size(pc, 1) == 1
                                if pc == gr_seg_im(j,k)
                                    ver_im(j,k) = pc; %(robust pixel)
                                else
                                    ver_im(j,k) = numClasses; % misclass (unrobust pixel)
                                    n_mis_ct = n_mis_ct + 1;
                                end
                            else
                                c = (pc == gr_seg_im(j, k));
                                if sum(c) ~= 0
                                    n_unk_ct = n_unk_ct + 1;
                                    ver_im(j,k) = numClasses - 1; % unknown pixel
                                else
                                    ver_im(j,k) = numClasses; % unrobust pixel
                                    n_mis_ct = n_mis_ct + 1;
                                end
                                
                            end
      
                        end
                    end                
                    ver_rs{i} = ver_im;
                    n_mis(i) = n_mis_ct;
                    n_unk(i) = n_unk_ct;
                    n_rb_ct = n_pixels - n_mis_ct - n_unk_ct;
                    n_rb(i) = n_rb_ct;
                    iou = jaccard(gr_seg_im, ver_im);
                    iou = iou(~isnan(iou));
                    riou(i) = sum(iou)/length(iou);
                    rv(i) = n_rb_ct/n_pixels;
                    rs(i) = (n_mis_ct + n_unk_ct)/n_att(i);
                end
            end
            
        end
        
        % verify robustness of classification RNNs (HSCC2023)
        function result = verify_sequence_robustness(obj, input_seq, epsilon, target, reachOptions)
            %
            % ---- Syntax ----
            % result = NN.verify_sequence_robustness(inputs, epsilon, target, reachOptions)
            %
            % ---- Inputs ----
            % inputs:
            %
            % ---- Outputs ---- 
            % @result: = 1: the network is robust
            %          = 0: the network is notrobust
            %          = 2: robustness is uncertain
            
            % Process inputs
            x = input_seq;
            n = size(x, 2);
            eps = epsilon;
            y  = target; % label/idx target
            ny = size(y,2);
            
            % Prepare input for reachability analysis
            X = [];
            for i=1:n
                X = [X Star(x(:,i) - eps, x(:, i) + eps)]; % construct sequence of input sets
            end
                        
            % compute reach sets
            Y = obj.reach(X, reachOptions);
            
            % Verification results
            if ny == n
                result = zeros(n,1);
                for i=1:n
                    result(i) = obj.checkRobust(Y(i), target(i));
                end
            else
                result = obj.checkRobust(Y(end), target);
            end
            
        end 

    end % end methods
    

    % helper functions
    methods
        
        % Check reachability options defined are allowed
        function reachOptions = validate_reach_options(obj, reachOptions)
            reach_method = reachOptions.reachMethod;
            if contains(reach_method, "exact")
                for i=1:length(obj.Layers)
                    if isa(obj.Layers{i}, "ODEblockLayer")
                        if ~isa(obj.Layers{i}.odemodel,'LinearODE')
                            warning("Exact reachability is not possible with a neural ODE layer (" + class(obj.Layers{i}.odemodel) + "). Switching to approx-star.");
                            reachOptions.reachMethod = "approx-star";
                        end
                    end
                    if isa(obj.Layers{i}, "SigmoidLayer") || isa(obj.Layers{i}, "TanhLayer")
                        warning("Exact reachability is not possible with layer " + class(obj.Layers{i}) + ". Switching to approx-star.");
                        reachOptions.reachMethod = "approx-star";
                    end
                end
            elseif contains(reach_method, "relax-star")
                if ~isfield(reachOptions, "relaxFactor")
                    error("Please, specify a relax factor value to perform relax-star reachability analysis")
                else
                    if reachOptions.relaxFactor < 0 || reachOptions.relaxFactor > 1
                        error('Invalid relaxFactor. The value of relax factor must be between 0 and 1');
                    end
                end
            end
            % Ensure reachability is done in a single core
            if ~contains(reach_method, 'exact')
                reachOptions.reachOption = 'single';
                reachOptions.numCores = 1;
            end
            
        end
        
        % Ensure input and parameter precision is the same
        function inputSet = consistentPrecision(obj, inputSet)
            % (assume parameters have same precision across layers)
            % approach: change input precision based on network parameters
            inputPrecision = class(inputSet(1).V);
            netPrecision = 'double'; % default
            for i=1:length(obj.Layers)
                if isa(obj.Layers{i}, "FullyConnectedLayer") || isa(obj.Layers{i}, "Conv2DLayer")
                    netPrecision = class(obj.Layers{i}.Weights);
                    break;
                end
            end
            if ~strcmp(inputPrecision, netPrecision)
                % input and parameter precision does not match
                warning("Changing input set precision to "+string(netPrecision));
                for i = 1:length(inputSet)
                    inputSet(i) = inputSet(i).changeVarsPrecision(netPrecision);
                end
            end
        end

        % Change paramters to gpu
        function obj = params2gpu(obj)
            % change the parameters layer by layer
            for i = 1:length(obj.Layers)
                gpuLayer = obj.Layers{i}.toGPU;
                obj.Layers{i} = gpuLayer;
            end
        end

        % Change params precision
        function obj = changeParamsPrecision(obj, precision)
            % change the parameters layer by layer
            for i = 1:length(obj.Layers)
                pLayer = obj.Layers{i}.changeParamsPrecision(precision);
                obj.Layers{i} = pLayer;
            end
        end

        % Create input set based on input vector and bounds
        function R = create_input_set(obj, x_in, disturbance, lb_allowable, ub_allowable) % assume tol is applied to every vale of the input
            % R = create_input_set(obj, x_in, disturbance, lb_allowable, ub_allowable)
            % @R = Star or ImageStar

            lb = x_in;
            ub = x_in;
            n = numel(x_in); % number of elements in array
            % Apply disturbance
            lb = lb - disturbance;
            ub = ub + disturbance;
            % Check is disturbance value is allowed (lb)
            if ~isempty(lb_allowable)
                for i=1:n
                    if lb(i) < lb_allowable(i)
                        lb(i) = lb_allowable(i);
                    end
                end
            end
            % Check is disturbance value is allowed (ub)
            if ~isempty(ub_allowable)
                for i=1:n
                    if ub(i) > ub_allowable(i)
                        ub(i) = ub_allowable(i);
                    end
                end
            end
            
            R = obj.set_or_imageset(lb, ub);

        end
        
        % Given input bounds, create input set
        function R = set_or_imageset(obj, lb, ub)
            if length(ub) ~= numel(ub) % not a vector, so ImageStar
                if contains(obj.reachMethod, 'zono')
                    R = ImageZono(lb,ub);
                else
                    R = ImageStar(lb,ub);
                end
            else
                if contains(obj.reachMethod, 'zono')
                    R = Zono(lb,ub);
                else
                    R = Star(lb,ub);
                end
                for k=1:length(obj.Layers)
                    if isa(obj.Layers{k}, 'ImageInputLayer') || isa(obj.Layers{k}, "Conv2DLayer") || contains(class(obj.Layers{k}), "Pooling")
                        if contains(obj.reachMethod, 'zono')
                            R = ImageZono(lb,ub);
                        else
                            R = ImageStar(lb,ub);
                        end
                        break;
                    end
                end
            end
        end

        % Create unsafe/not robust region from a target label of a classification NN
        function Hs = robustness_set(obj, target, class_type)
            % @Hs: unsafe/not robust region defined as a HalfSpace
            %  - target: label idx of the given input set
            %  - class_type: assume max, but could also be min like in ACAS Xu ('min', 'max')

            outSize = obj.OutputSize;
            if outSize == 0 % output size was not properly defined when creating the NN
                layer = obj.Layers{end};
                if isa(layer, "FullyConnectedLayer")
                    outSize = length(layer.Bias);
                else
                    error("Output size is set to 0, but it must be >= 1");
                end
            elseif target > outSize
                error("Target idx must be less than or equal to the output size of the NN.");
            end

            % Define HalfSpace Matrix and vector
            G = ones(outSize,1);
            G = diag(G);
            G(target, :) = [];
            if strcmp(class_type, "max")
                G = -G;
                G(:, target) = 1;
            elseif strcmp(class_type, "min")
                G(:, target) = -1;
            end
%             g = zeros(height(G),1);

            % Create HalfSapce to define robustness specification
            Hs = [];
            for i=1:height(G)
                Hs = [Hs; HalfSpace(G(i,:), 0)];
            end
        end

        % start parallel pool for computing
        function start_pool(obj)

            if obj.numCores > 1
                % If running inside a parfeval worker, cannot spawn a nested
                % parpool. Whatever pool is visible (or none) is what reach's
                % parfor will use — it falls back to serial when no pool.
                if ~isempty(getCurrentTask())
                    return;
                end
                % GRACEFUL FALLBACK: a parpool can fail to start (e.g. a broken local
                % cluster profile -> "MATLAB worker shut down ... status 1"). That must
                % NOT crash reach into 'unknown' -- serial reach is the SAME result, just
                % slower. On any failure, downgrade to serial (numCores=1); the dispatcher
                % then leaves reachOption non-parallel and the reach parfor runs serially.
                try
                    poolobj = gcp('nocreate'); % If no pool, do not create new one.
                    if isempty(poolobj)
                        cl = parcluster();
                        if cl.NumWorkers < obj.numCores
                            cl.NumWorkers = obj.numCores;
                        end
                        % evalc captures "Starting parallel pool..." / "Connected
                        % to parallel pool with N workers." chatter; the pool is
                        % otherwise unaffected (gcp/parfor pick it up normally).
                        evalc('parpool(cl, obj.numCores);');
                    else
                        if poolobj.NumWorkers ~= obj.numCores
                            evalc('delete(poolobj);'); % delete old; suppress "shutting down" message
                            cl = parcluster();
                            if cl.NumWorkers < obj.numCores
                                cl.NumWorkers = obj.numCores;
                            end
                            evalc('parpool(cl, obj.numCores);'); % start new; suppress "Connected to" message
                        end
                    end
                catch ME
                    warning('NN:parpoolFallback', ...
                        'parpool(%d) failed to start (%s) -> serial reach.', ...
                        obj.numCores, regexprep(ME.message, '\s+', ' '));
                    obj.numCores = 1;   % fall back to serial; reach result is identical
                end
            end
        end
        
        % evaluate NN when no connections are defined
        function y = evaluate_noConns(obj, x)
            y = x;
            % reset eval related parameters
            obj.features = cell(1, length(obj.Layers));
            for i=1:obj.numLayers
                y = obj.Layers{i}.evaluate(y);
                obj.features{i} = y;
            end
        end
        
        % evaluate NN based on connections table (test it)
        function y = evaluate_withConns(obj, x)
            % rest eval values
            obj.features = cell(1, obj.numLayers); % store output for each layer
            obj.input_vals = cell(1, obj.numLayers); % store input for each layer
           
            % Evaluate layer-by-layer based on connection graph
            for i=1:height(obj.Connections)
                % 1) Get name and index of layer
                source = obj.Connections.Source(i);
                % ensure we get just the name and not specific properties
                source = split(source, '/');
                source = source{1};
                source_indx = obj.name2indx(source); % indx in Layers array
                
                % 2) Get input to layer
                if i > 1
                    x = obj.input_vals{source_indx}; % get inputs to layer unless it's the first layer
                else
                    obj.input_vals{1} = x;
                end
                
                % 3) evaluate layer
                exec_len = length(obj.features);
                % ensure layer has not been evaluated yet
                if isempty(obj.features{source_indx})
                    if isa(obj.Layers{source_indx}, 'MaxUnpooling2DLayer')
                        obj.Layers{source_indx}.MaxPoolIndx = obj.Layers{obj.name2indx(obj.Layers{source_indx}.PairedMaxPoolingName)}.MaxIndx;
                        obj.Layers{source_indx}.MaxPoolSize = obj.Layers{obj.name2indx(obj.Layers{source_indx}.PairedMaxPoolingName)}.InputSize;
                    end
                    y = obj.Layers{source_indx}.evaluate(x);
                    obj.features{source_indx} = y;
                else
                    % DAG fix: source already evaluated by an earlier
                    % iteration; reuse its stored output instead of
                    % carrying the previous iteration's `y` forward.
                    y = obj.features{source_indx};
                end
                
                % 4) save inputs to destination layer
                dest = obj.Connections.Destination(i);
                dest = split(dest, '/');
                dest_name = dest{1};
                dest_indx = obj.name2indx(dest_name); % indx in Layers array
                % check if there source has multiple inputs (concat layer, unpooling ...)
                % Note: dest like "layer/in1" splits to ["layer", "in1"] with length 2
                if length(dest) > 1
                    % unpooling option
                    if isa(obj.Layers{dest_indx}, 'MaxUnpooling2DLayer')
                        destP = dest{2};
                        if strcmp(destP, 'in')
                            obj.input_vals{dest_indx} = y; % store layer input
                        else
                            error("Destination not valid ("+string(obj.Connections.Destination(i))+")");
                        end
                    % concatenation layers (2 or more inputs with specific order {in1, in2, ... inX})
                    elseif contains(class(obj.Layers{dest_indx}), 'Concatenation')
                        destP = dest{2};
                        if startsWith(destP, 'in')
                            input_num = str2double(destP(3:end));
                        else
                            error("Destination not valid ("+string(obj.Connections.Destination(i))+")");
                        end
                        obj.input_vals{dest_indx}{input_num} = y;
                    % concatenation layers (2 or more inputs with specific order {in1, in2, ... inX})
                    elseif isa(obj.Layers{dest_indx}, 'DepthConcatenationLayer')
                        destP = dest{2};
                        if startsWith(destP, 'in')
                            input_num = str2double(destP(3:end));
                        else
                            error("Destination not valid ("+string(obj.Connections.Destination(i))+")");
                        end
                        obj.input_vals{dest_indx}{input_num} = y;
                    elseif isa(obj.Layers{dest_indx}, 'AdditionLayer') ...
                            || isa(obj.Layers{dest_indx}, 'ElementwiseProductLayer') ...
                            || isa(obj.Layers{dest_indx}, 'ElementwiseDivisionLayer') ...
                            || isa(obj.Layers{dest_indx}, 'DynamicMatmulLayer')
                        destP = dest{2};
                        if startsWith(destP, 'in')
                            input_num = str2double(destP(3:end));
                        else
                            error("Destination not valid ("+string(obj.Connections.Destination(i))+")");
                        end
                        obj.input_vals{dest_indx}{input_num} = y;
                    else
                        error("Destination not valid ("+string(obj.Connections.Destination(i))+")");
                    end
                else
                    obj.input_vals{dest_indx} = y;
                end
            end
                
            % Check if last layer is executed (default is last layer is not executed, but in the 
            % case of the PixelClassificationLayer this is necessary)
            % Assume last layer in array is the output layer
            if isempty(obj.features{end})
                x = obj.input_vals{end};
                y = obj.Layers{end}.evaluate(x);
                obj.features{end} = y;
            end
        end
        
        % reach NN when no connections are defined (test it)
        function outSet = reach_noConns(obj, inSet)
            % Initialize variables
            obj.reachSet = cell(1, obj.numLayers);
            obj.reachTime = zeros(1, obj.numLayers);
            if strcmp(obj.dis_opt, 'display')
                fprintf('\nPerform reachability analysis for the network %s...', obj.Name);
            end
            % Begin reach set computation
            rs = inSet;
            for i=2:obj.numLayers+1
                if strcmp(obj.dis_opt, 'display')
                    fprintf('\nPerforming analysis for Layer %d (%s)...', i-1, obj.Layers{i-1}.Name);
                end
                start_time = tic;
                disp(['Reachability for layer ' num2str(i-1) ' :'])
                rs_new = obj.Layers{i-1}.reach(rs, obj.reachMethod, obj.reachOption, obj.relaxFactor, obj.dis_opt, obj.lp_solver);
                obj.reachTime(i-1) = toc(start_time); % track reach time for each layer
                rs = rs_new; % get input set to next layer
                obj.reachSet{i-1} = rs_new; % store output set for layer
            end
            % Output
            outSet = rs_new;
        end

        % reach NN based on connections table (test it)
        function outSet = reach_withConns(obj, inSet, varargin)
            % Initialize variables to store reachable sets and computation time
            obj.reachSet = cell(1, obj.numLayers);
            obj.reachTime = zeros(1, obj.numLayers);
            obj.input_sets = cell(1, height(obj.Connections)); % store input reach sets for each layer
            if strcmp(obj.dis_opt, 'display')
                fprintf('\nPerform reachability analysis for the network %s...', obj.Name);
            end

            if nargin == 3
                reachType = varargin{1};
            else
                reachType = 'default';
            end

            % Begin reachability computation
            for i=1:height(obj.Connections)

                % 1) Get name and index of layer
                source = obj.Connections.Source(i);
                % ensure we get just the name and not specific properties
                source = split(source, '/');
                source = source{1};
%                 fprintf('\n layer reachability: %s', source);
                source_indx = obj.name2indx(source); % indx in Layers array
                
                % 2) Get input to layer
                if i > 1
                    inSet = obj.input_sets{source_indx}; % get inputs to layer unless it's the first layer
                end
                
                % 3) reach layer
                exec_len = length(obj.reachSet);
                % ensure layer has not been eexcuted yet
                if exec_len >= source_indx && isempty(obj.reachSet{source_indx})
                    if strcmp(obj.dis_opt, 'display')
                        fprintf('\nPerforming analysis for Layer %d (%s)...', i-1, source);
                    end
                    t = tic;
                    if strcmp(reachType, 'sequence')
                        outSet = obj.Layers{source_indx}.reachSequence(inSet, obj.reachMethod, obj.reachOption, obj.relaxFactor, obj.dis_opt, obj.lp_solver);
                    else
                        outSet = obj.Layers{source_indx}.reach(inSet, obj.reachMethod, obj.reachOption, obj.relaxFactor, obj.dis_opt, obj.lp_solver);
                    end
                    obj.reachTime(source_indx) = toc(t);
                    obj.reachSet{source_indx} = outSet;
                else
                    % DAG fix: source already reached; reuse stored set.
                    outSet = obj.reachSet{source_indx};
                end
                
                % 4) save inputs to destination layer
                dest = obj.Connections.Destination(i);
                dest = split(dest, '/');
                dest_name = dest{1};
                dest_indx = obj.name2indx(dest_name); % indx in Layers array
                % check if there source has multiple inputs (concat layer, unpooling ...)
                if length(dest) > 1
                    % unpooling option
                    if isa(obj.Layers{dest_indx}, 'MaxUnpooling2DLayer')
                        destP = dest{2};
                        if strcmp(destP, 'in')
                            obj.input_sets{dest_indx} = outSet; % store layer input
                        elseif strcmp(destP, 'indices')
                            obj.Layers{dest_indx}.MaxPoolIndx = obj.Layers{source_indx}.MaxIndx;
                        elseif strcmp(destP, 'size')
                            obj.Layers{dest_indx}.MaxPoolSize = obj.Layers{source_indx}.InputSize;
                        else
                            error("Destination not valid ("+string(obj.Connections.Destination(i))+")");
                        end
                    % concatenation layers (2 or more inputs with specific order {in1, in2, ... inX})
                    elseif contains(class(obj.Layers{dest_indx}), 'Concatenation')
                        destP = dest{2};
                        if startsWith(destP, 'in')
                            input_num = str2double(destP(3:end));
                        else
                            error("Destination not valid ("+string(obj.Connections.Destination(i))+")");
                        end
                        obj.input_sets{dest_indx}{input_num} = outSet;
                    % concatenation layers (2 or more inputs with specific order {in1, in2, ... inX})
                    elseif isa(obj.Layers{dest_indx}, 'DepthConcatenationLayer')
                        destP = dest{2};
                        if startsWith(destP, 'in')
                            input_num = str2double(destP(3:end));
                        else
                            error("Destination not valid ("+string(obj.Connections.Destination(i))+")");
                        end
                        obj.input_sets{dest_indx}{input_num} = outSet;
                    elseif isa(obj.Layers{dest_indx}, 'AdditionLayer') ...
                            || isa(obj.Layers{dest_indx}, 'ElementwiseProductLayer') ...
                            || isa(obj.Layers{dest_indx}, 'ElementwiseDivisionLayer') ...
                            || isa(obj.Layers{dest_indx}, 'DynamicMatmulLayer')
                        destP = dest{2};
                        if startsWith(destP, 'in')
                            input_num = str2double(destP(3:end));
                        else
                            error("Destination not valid ("+string(obj.Connections.Destination(i))+")");
                        end
                        obj.input_sets{dest_indx}{input_num} = outSet;
                    else
                        error("Destination not valid ("+string(obj.Connections.Destination(i))+")");
                    end
                else
                    obj.input_sets{dest_indx} = outSet;
                end
            end
            % Check if last layer is executed (default is last layer is not executed, but in the
            % case of the PixelClassificationLayer this is necessary)
            % Assume last layer in array is the output layer
            if isempty(obj.reachSet{end})
                % SOUNDNESS: a final layer is never a connection SOURCE, so the
                % loop above never executes it. For a MULTI-INPUT final layer
                % (e.g. a final Concatenation) its gathered inputs live in
                % input_sets{numLayers}; using reachSet{end-1} would silently
                % drop all inputs but one and produce a wrong (wrong-dim) set.
                if numel(obj.input_sets) >= obj.numLayers && ~isempty(obj.input_sets{obj.numLayers})
                    inSet = obj.input_sets{obj.numLayers};
                else
                    inSet = obj.reachSet{end-1};
                end
                if strcmp(reachType, 'sequence')
                    outSet = obj.Layers{end}.reachSequence(inSet, obj.reachMethod, obj.reachOption, obj.relaxFactor, obj.dis_opt, obj.lp_solver);
                else
                    outSet = obj.Layers{end}.reach(inSet, obj.reachMethod, obj.reachOption, obj.relaxFactor, obj.dis_opt, obj.lp_solver);
                end
                obj.reachSet{end} = outSet;
            end
        end
        
        % return the indices of layers of the specified types
        function layers = get_layer_indices(obj, layer_types)
            layers = [];
            for l = 1:length(obj.Layers)
                for n = 1:length(layer_types)
                    if isa(obj.Layers{l}, layer_types(n))
                        layers = [layers l];
                    end
                end
            end
        end
        
    end % end helper functions
    
    
    methods % semantic segmentation helper functions
    
         % get possible classes of all pixels
        function pc_rs = getPixelClassReachSet(obj, R, rs_id)
            % pc_rs = getPixelClassReachSet(obj, rs_id)
            % @rs_id: reach set id
            % @pc_rs: pixel class reach set
            
            if rs_id < 1 || rs_id > length(R)
                error('Invalid reach set index');
            end
            
            rs = R(rs_id);
            h = rs.height;
            w = rs.width;
            pc_rs = cell(h, w);
            
            for i=1:h
                for j=1:w
                    pc_rs{i, j} = obj.getPixelClasses(R, rs_id, i, j);
                end
            end      
        end
        
        % get all possible classes of a pixels
        function pc = getPixelClasses(~, R, rs_id, h_id, w_id)
            % pc = getPixelClasses(obj, rs_id, h_id, w_id)
            % @rs_id: reach set id
            % @h_id: height index of the pixel
            % @w_id; width index of the pixel
            % @pc: an array of all possible classes of the pixel x(h_id, w_id)
            
            rs = R(rs_id); 
            if h_id < 1 || h_id > rs.height
                error('Invalid height index');
            end
            
            if w_id < 1 || w_id > rs.width
                error('Invalid weight index');
            end
            
            nc = rs.numChannel;
            xmin = zeros(nc,1);
            xmax = zeros(nc,1);
            
            for i=1:nc
                [xmin(i), xmax(i)] = rs.estimateRange(h_id, w_id, i);
            end
            
            max_xmin = max(xmin);
            c = (xmax >= max_xmin);
            pc = find(c);          
        end
        
        % Plot verification result of segmentation task
        function [f1, f2] = plot_segmentation_output_set(obj, verifiedOutput, segImg, figSize)
            %
            % ---- Syntax ----
            % [f1, f2, f3] = plot_segmentation_output_set(obj, verifiedOutput, segImg)
            %
            % ---- Inputs ----
            % @verifiedOutput: verified output of semantic segmentation NN (output of verify_segmentation)
            % @segImgs: ground truth semantic seg images
            % figSize (optional), e.g. [400, 400]
            % 
            % ---- Outputs ----
            % @f1: figure handle of ground truth plot
            % @f2: figure handle of verified output set plot
            
            % Process inputs
            pl_rs = verifiedOutput; % verified output labels
            pl_gr = segImg; % ground truth segmentation image      
            gr_RGB = label2rgb(pl_gr);
            rs_RGB = label2rgb(pl_rs);

            % Get grounf truth info
            gr_unique = unique(pl_gr);
            m1 = length(gr_unique);
            [IND1,in_map1] = rgb2ind(gr_RGB, m1);
            map1 = obj.getColorMap(pl_gr, IND1, in_map1);
            classes1 = obj.Layers{obj.numLayers}.getClasses(gr_unique); 
            
            % Get verified class info
            rs_unique = unique(pl_rs);
            m2 = length(rs_unique);
            [IND2,in_map2] = rgb2ind(rs_RGB, m2);
            map2 = obj.getColorMap(pl_rs, IND2, in_map2);
            classes2 = obj.Layers{obj.numLayers}.getClasses(rs_unique); 
        
            % Set figure size before saving
            if ~exist("figSize", "var")
                figSize = [400 400];
            end
            
            % Create ground truth plot
            f1 = figure;
            ax1 = gca;
            imshow(gr_RGB);
            colormap(ax1,map1);
            cbh1 = colorbar(ax1);
            xtick = 1/(2*m1):1/m1:1;
            cbh1.Ticks = xtick;               
            cbh1.TickLabels = classes1;
            truesize(figSize);
            
            % Create verified output plot
            f2 = figure;
            ax2 = gca;
            imshow(rs_RGB);
            colormap(ax2,map2);
            cbh2 = colorbar(ax2);
            xtick = 1/(2*m2):1/m2:1;
            cbh2.Ticks = xtick;               
            cbh2.TickLabels = classes2;
            truesize(figSize);
            
        end

        % get color map corresponding to the RGB image output of label2rgb()
        function map = getColorMap(~, C, IND, in_map)
            % @C: is the label index matrix
            % @IND:
            % @in_map:
            % @map: return color_map corresponding to the label index in C
            
            % author: Dung Tran
            % date: 4/23/2020
            
            C_unique = unique(C);
            n = length(C_unique);
            [nC, mC] = size(C);
            map = zeros(n, 3);
            for i=1:n
                cat = C_unique(i);
                flag = 0;
                for j=1:nC
                    for k=1:mC
                        if C(j,k) == cat
                            id = IND(j, k) + 1;
                            map(i, :) = in_map(id, :);
                            flag = 1;
                            break;
                        end
                    end
                    if flag == 1
                        break;
                    end
                end
            end
 
        end

    end

    methods (Static)  % semantic segmentation helper functions

        % get paired max pooling layer name
        function maxpooling_layer_name = getPairedMaxPoolingName(Connections, unpooling_layer_name)
            % @unpooling_layer_name: the name of the unmaxpooling layer
            % @maxpooling_layer_name: the name of the paired max pooling layer           
            
            if isempty(Connections)
                error('No connection table');
            end
            
            if ~ischar(unpooling_layer_name)
                error('Invalid unpooling_layer_name');
            else
                dest_name = sprintf("%s/indices", unpooling_layer_name);
            end
            
            n = size(Connections, 1);
            source_name = [];
            for i=1:n                
                if strcmp(Connections.Destination(i), dest_name)
                    source_name = Connections.Source(i);
                    break;
                end
            end
            
            if isempty(source_name)
                error('Unknown destination name');
            end
            
            maxpooling_layer_name = erase(source_name{1}, "/indices");            
        end
    
    end
    
end

