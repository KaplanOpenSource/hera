import { Box, Typography } from '@mui/material';
import { useWorkflowRunStore, WorkflowRunStatus } from '../../stores/useWorkflowRunStore';
import { WorkflowOutputView } from '../workflow/log/WorkflowOutputView';
import { useAppletLogFilters } from './useAppletLogFilters';

// The log of this browser tab's run of one workflow, with no past-runs list.
export const AppletRunLog = ({
  workflowName,
}: {
  workflowName: string,
}) => {
  const run = useWorkflowRunStore((state) => { return state.runs[workflowName]; });
  useAppletLogFilters();

  let error: string | null = null;
  if (run?.status === WorkflowRunStatus.Error) {
    error = run.error;
  }

  return (
    <Box sx={{ flexGrow: 1, display: 'flex', flexDirection: 'column', minHeight: 0 }}>
      {run && (
        <WorkflowOutputView
          // A different run starts a fresh view, not the old one's scroll spot.
          key={run.token}
          running={run.status === WorkflowRunStatus.Running}
          chunks={run.chunks}
          error={error}
        />
      )}
      {!run && (
        <Typography sx={{ p: 2 }} color="text.secondary">No run yet.</Typography>
      )}
    </Box>
  );
};
