function [macroF1, macroACC] = computeMacroF1AndACC(confusionMatrix)
    % confusionMatrix: 9x9 matrix, where confusionMatrix(i, j) is the number of instances
    % that are classified as class j but actually belong to class i.

    numClasses = size(confusionMatrix, 1);
    
    precision = zeros(numClasses, 1);
    recall = zeros(numClasses, 1);
    accuracy = zeros(numClasses, 1);
    
    for i = 1:numClasses
        TP = confusionMatrix(i, i); % True Positives
        FP = sum(confusionMatrix(:, i)) - TP; % False Positives
        FN = sum(confusionMatrix(i, :)) - TP; % False Negatives
        
        % Calculate precision and recall
        if (TP + FP) > 0
            precision(i) = TP / (TP + FP);
        else
            precision(i) = 0; % Avoid division by zero
        end
        
        if (TP + FN) > 0
            recall(i) = TP / (TP + FN);
        else
            recall(i) = 0; % Avoid division by zero
        end
        
        % Calculate accuracy for each class
        totalSamples = sum(confusionMatrix(i, :));
        if totalSamples > 0
            accuracy(i) = TP / totalSamples;
        else
            accuracy(i) = 0; % Avoid division by zero
        end
    end
    
    % Calculate F1 score for each class
    F1 = zeros(numClasses, 1);
    for i = 1:numClasses
        if (precision(i) + recall(i)) > 0
            F1(i) = 2 * (precision(i) * recall(i)) / (precision(i) + recall(i));
        else
            F1(i) = 0; % Avoid division by zero
        end
    end
    
    % Calculate macro F1 score
    macroF1 = mean(F1);
    
    % Calculate macro accuracy
    macroACC = mean(accuracy);
end
