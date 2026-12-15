import { Box, Paper, Typography } from '@mui/material';
import { DocumentObj } from '../../objects/DocumentObj';
import { WorkflowDesc } from '../../shared/types';
import { RunWorkflowButton } from '../workflow/RunWorkflowButton';
import { AppletCanvas } from './AppletCanvas';
import { AppletParamsForm } from './AppletParamsForm';
import { AppletRunLog } from './AppletRunLog';
import { AppletLayout } from './layout/AppletLayout';
import { AppletLayoutView } from './layout/AppletLayoutView';

// The ready applet: the title, the form, the Run button, the read-only graph and the log.
export const AppletContent = ({
  projectName,
  workflowName,
  title,
  savedDoc,
  desc,
  setDesc,
  layout,
}: {
  projectName: string,
  workflowName: string,
  // The applet name for an applet document, else the workflow name.
  title: string,
  savedDoc: DocumentObj,
  desc: WorkflowDesc,
  setDesc: (desc: WorkflowDesc) => void,
  // The author's arrangement of the title and form; without it they show as a plain list.
  layout?: AppletLayout,
}) => {
  return (<>
    {!layout && (
      <Typography variant="h4">
        {title}
      </Typography>
    )}
    {/* A long form scrolls inside its own box, so the page never does. */}
    {!layout && (
      <Box sx={{ maxWidth: '900px', flex: '0 1 auto', minHeight: 0, overflowY: 'auto' }}>
        <AppletParamsForm desc={desc} setDesc={setDesc} />
      </Box>
    )}
    {layout && (
      <Box sx={{ flex: '0 1 auto', minHeight: 0, overflowY: 'auto' }}>
        <AppletLayoutView layout={layout} title={title} desc={desc} setDesc={setDesc} />
      </Box>
    )}
    {/* No save is passed: the applet never saves the document. */}
    <Box sx={{ display: 'flex' }}>
      <RunWorkflowButton
        projectName={projectName}
        workflowName={workflowName}
        doc={{ ...savedDoc.data, desc }}
      />
    </Box>
    {/* Side by side, filling the rest of the page; a long log scrolls inside its own box. */}
    <Box sx={{ display: 'flex', gap: 2, flex: '1 1 0', minHeight: '240px' }}>
      <Paper variant="outlined" sx={{ flex: 1, minWidth: 0, minHeight: 0, overflow: 'hidden', display: 'flex', flexDirection: 'column' }}>
        <AppletCanvas workflowName={workflowName} desc={desc} />
      </Paper>
      <Paper variant="outlined" sx={{ flex: 1, minWidth: 0, minHeight: 0, overflow: 'hidden', display: 'flex', flexDirection: 'column' }}>
        <AppletRunLog workflowName={workflowName} />
      </Paper>
    </Box>
  </>);
};
