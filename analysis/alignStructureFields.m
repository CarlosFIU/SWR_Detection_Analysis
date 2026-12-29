function alignedStruct = alignStructureFields(inputStruct, templateFields)
    % Initialize an aligned structure with the template fields
    alignedStruct = struct();
    for i = 1:length(templateFields)
        fieldName = templateFields{i};
        if isfield(inputStruct, fieldName)
            alignedStruct.(fieldName) = inputStruct.(fieldName);
        else
            alignedStruct.(fieldName) = []; % Add missing field as empty
        end
    end
end
