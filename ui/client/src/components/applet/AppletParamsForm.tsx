import { Box, Typography } from '@mui/material';
import { WorkflowDesc } from '../../shared/types';
import { getWorkflowBlock } from '../../shared/workflow';
import { AppletParamRow } from './AppletParamRow';
import { descWithParamValue, paramLeavesOf, parametersNodeNames } from './appletParams';

// The applet's form: one section per general.Parameters node, one field per value.
export const AppletParamsForm = ({
  desc,
  setDesc,
}: {
  desc: WorkflowDesc,
  setDesc: (desc: WorkflowDesc) => void,
}) => {
  const block = getWorkflowBlock(desc.workflow);
  const nodeNames = parametersNodeNames(block);

  return (
    <>
      {nodeNames.map(nodeName => (
        <Box
          key={nodeName}
          component="section"
          aria-label={nodeName}
          sx={{ display: 'flex', flexDirection: 'column', gap: 1.5, mb: 3 }}
        >
          <Typography variant="h6">{nodeName}</Typography>
          {paramLeavesOf(block?.nodes?.[nodeName]?.Execution?.input_parameters ?? {}).map(leaf => (
            <AppletParamRow
              key={leaf.path}
              label={leaf.label}
              value={leaf.value}
              setValue={value => setDesc(descWithParamValue(desc, nodeName, leaf.path, value))}
            />
          ))}
        </Box>
      ))}
    </>
  );
};
