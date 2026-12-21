function validate_legacy_cec13
% Reduced-budget integration test, not a competition experiment.
root = fileparts(mfilename('fullpath'));
cd(root);
unzip('input_data.zip',root);
assert(isfile('input_data/shift_data.txt'),'Missing shift data');
assert(isfile('input_data/M_D10.txt'),'Missing rotation data');
src = fileread('cec13_func.cpp');
src = regexprep(src,'#include\s*<WINDOWS.H>','');
src = strrep(src,'%Lf','%lf');
src = strrep(src,'printf("\\n Error: Cannot open input file for reading \\n");','mexErrMsgTxt("Missing benchmark data");');
src = strrep(src,'printf("\\nError: there is insufficient memory available!\\n");','mexErrMsgTxt("Allocation failed");');
tmp = tempname; mkdir(tmp);
p = fullfile(tmp,'cec13_portable.cpp');
fid = fopen(p,'w'); assert(fid>0); fwrite(fid,src); fclose(fid);
mex('-R2017b','-outdir',root,'-output','cec13_native',p);
assert(exist('cec13_native','file')==3,'Native MEX required');
D=10; PS=20; iterations=10; budget=PS*iterations;
bias=[-1400:100:-100 100:100:1400];
shift=readmatrix('input_data/shift_data.txt','FileType','text');
xopt=shift(1,1:D)';
rng(42);
X=[xopt, zeros(D,1), 200*rand(D,3)-100];
results=nan(28,8);
for f=1:28
    try
        v=cec13_native(X,f);
        assert(isequal(size(v),[1,size(X,2)]) && all(isfinite(v)));
        assert(abs(v(1)-bias(f))<1e-4,'Known optimum mismatch');
        for k=1:size(X,2)
            q=cec13_native(X(:,k),f);
            assert(abs(q-v(k))<=1e-9*max(1,abs(q)),'Batch/scalar mismatch');
        end
        [x,b,n,~]=FFOA_sub(@cec13_native,D,PS,iterations,-100,100,budget,bias(f),1,nan(2,1),2,2,2,0.5,0.5,f);
        raw=cec13_native(x(:),f);
        assert(all(isfinite(x)) && all(abs(x)<=100) && isfinite(b));
        assert(n>=PS && n<=budget && mod(n,PS)==0);
        assert(abs(raw-b)<=1e-7*max(1,abs(raw)),'Returned fitness mismatch');
        assert(raw>=bias(f)-1e-4,'Below reference optimum');
        results(f,:)=[f,v(1),bias(f),raw,raw-bias(f),n,1,1];
        fprintf('F%02d PASS error=%g FES=%d\n',f,raw-bias(f),n);
    catch ME
        results(f,1)=f; results(f,7:8)=0;
        fprintf(2,'F%02d FAIL: %s\n',f,ME.message);
    end
end
T=array2table(results,'VariableNames',{'Function','OptimumValue','ExpectedBias','BestFitness','Error','FES','EvaluatorAndOptimizerPass','Pass'});
writetable(T,'legacy_validation.csv');
disp(T);
assert(all(results(:,8)==1),'One or more benchmark integration checks failed');
end
