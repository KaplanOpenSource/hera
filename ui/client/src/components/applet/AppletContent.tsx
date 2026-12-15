import { Box, Paper, Typography } from '@mui/material';
import { DocumentObj } from '../../objects/DocumentObj';
import { WorkflowDesc } from '../../shared/types';
import { RunWorkflowButton } from '../workflow/RunWorkflowButton';
import { AppletParamsForm } from './AppletParamsForm';
import { AppletRunLog } from './AppletRunLog';

// The ready applet: the title, the form, the Run button and the log.
export const AppletContent = ({
  projectName,
  workflowName,
  savedDoc,
  desc,
  setDesc,
}: {
  projectName: string,
  workflowName: string,
  savedDoc: DocumentObj,
  desc: WorkflowDesc,
  setDesc: (desc: WorkflowDesc) => void,
}) => {
  return (<>
    <Typography variant="h4">
      {workflowName}
    </Typography>
    <Box sx={{ maxWidth: '900px' }}>
      <AppletParamsForm desc={desc} setDesc={setDesc} />
    </Box>
    {/* No save is passed: the applet never saves the document. */}
    <Box sx={{ display: 'flex' }}>
      <RunWorkflowButton
        projectName={projectName}
        workflowName={workflowName}
        doc={{ ...savedDoc.data, desc }}
      />
    </Box>
    {/* A fixed height, so a long log scrolls inside its own box. */}
    <Paper variant="outlined" sx={{ height: '70vh', minHeight: '320px', display: 'flex', flexDirection: 'column' }}>
      <AppletRunLog workflowName={workflowName} />
    </Paper>
  </>);
};
