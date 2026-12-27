import { Box } from '@mui/material';
import { WorkflowDesc } from '../../shared/types';
import { WorkflowEditor } from '../workflow/WorkflowEditor';

// The workflow graph, read-only, so the user sees the flow and which step runs.
export const AppletCanvas = ({
  workflowName,
  desc,
}: {
  workflowName: string,
  desc: WorkflowDesc,
}) => {
  // The applet never changes the workflow.
  const ignoreEdit = () => {};

  // The padding takes up the graph's negative margins.
  return (
    <Box sx={{ p: 2, overflow: 'hidden', display: 'flex', flexDirection: 'column', height: '100%', minHeight: 0 }}>
      <WorkflowEditor
        workflow={desc.workflow}
        setWorkflow={ignoreEdit}
        workflowName={workflowName}
        readOnly
      />
    </Box>
  );
};
