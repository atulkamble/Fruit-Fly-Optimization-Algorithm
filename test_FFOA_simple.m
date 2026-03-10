clear all
clc

% Simplified parameters for quick testing
Xmin=-100;
Xmax=100;
runs=1;  % Reduced from 5 to 1 for quick testing
rand('state',sum(100*clock));
x__axis=1.2*rand();
y__axis=1.2*rand();

fhd=str2func('cec13_func');
foptimal=[-1400:100:-100 100:100:1400];                                                                           

tipoF      = 2;
opposition = 2;
tipoCR     = 2;

fname_FFOA = strcat('FFOA','_opp_',num2str(opposition),'_tf_',num2str(tipoF),'_CR_',num2str(tipoCR),'_');

D=10;  % Only test D=10 for quick execution

clear xbest fbest

% Test only first 3 functions  
for i=1:3
    
    pop_size=50; 
    iter_max=100;  % Reduced from 2000 to 100 for quick testing
    
    MaxFES=pop_size*iter_max;
    Record_MaxFES=[0.01 0.1:0.1:1]*MaxFES;    
    Inf_matrix=zeros(11,5);
    
    clear error_best xbest fbest error_best
    
    for j=1:runs
        [x_best,f_bestval,FES,Inf_matrix] = FFOA_sub(fhd,D,pop_size,iter_max,Xmin,Xmax,Record_MaxFES,foptimal(i),j,Inf_matrix,tipoF,tipoCR,opposition,x__axis,y__axis,i);
        xbest(j,:)=x_best;
        fbest(i,j)=f_bestval;
        error_best(i,j) =f_bestval -foptimal(i);
        fbest_mean = mean(fbest(i,:)-foptimal(i));
        
        fprintf('Run: %d/%d\t\tFunc: %d D: %d\t\tFbest: %f\tFopt: %f\t\tError: %e\t\tFES: %d/%d\tMeanF: %f\n', ...
                j,runs,i,D,fbest(i,j),foptimal(i),fbest(i,j)-foptimal(i),FES,MaxFES,fbest_mean);
    end
    statistics_f(i,:) = [min(error_best(i,:)) max(error_best(i,:)) median(error_best(i,:)) mean(error_best(i,:)) std(error_best(i,:))];
end

fprintf('\n\nSimple Test Complete!\n');
fprintf('Statistics for %d functions:\n', size(statistics_f,1));
fprintf('Function\tMin\t\tMax\t\tMedian\t\tMean\t\tStd\n');
for i=1:size(statistics_f,1)
    fprintf('%d\t\t%.4e\t%.4e\t%.4e\t%.4e\t%.4e\n', i, statistics_f(i,1), statistics_f(i,2), statistics_f(i,3), statistics_f(i,4), statistics_f(i,5));
end
