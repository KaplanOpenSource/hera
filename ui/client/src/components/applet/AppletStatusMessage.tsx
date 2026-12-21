import { Typography } from '@mui/material';
import { AppletPageStatus } from './AppletPageStatus';

const STATUS_MESSAGES: { [status: string]: string } = {
  [AppletPageStatus.Loading]: 'Loading applet…',
  [AppletPageStatus.NoProject]: 'Project not found',
  [AppletPageStatus.NoDocument]: 'Workflow not found',
  [AppletPageStatus.NotWorkflow]: 'This document is not a workflow',
};

// The message shown instead of the applet when the page is not ready.
export const AppletStatusMessage = ({
  status,
}: {
  status: AppletPageStatus,
}) => {
  return (
    <Typography>
      {STATUS_MESSAGES[status]}
    </Typography>
  );
};
