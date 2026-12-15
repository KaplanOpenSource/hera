import { Box, Paper, Typography } from '@mui/material';
import { useEffect, useMemo, useState } from 'react';
import { useParams } from 'react-router-dom';
import { FetchProjects } from '../../io/FetchProjects';
import { DocumentObj } from '../../objects/DocumentObj';
import { WorkflowDesc } from '../../shared/types';
import { getWorkflowBlock, isWorkflowDoc } from '../../shared/workflow';
import { useProjectListStore } from '../../stores/useProjectListStore';
import { useProjectStore } from '../../stores/useProjectStore';
import { RunWorkflowButton } from '../workflow/RunWorkflowButton';
import { AppletParamsForm } from './AppletParamsForm';
import { AppletPageStatus } from './AppletPageStatus';
import { AppletRunLog } from './AppletRunLog';
import { AppletStatusMessage } from './AppletStatusMessage';

// True when the saved document holds a workflow that can be shown.
const isShowableWorkflow = (savedDoc: DocumentObj) => {
  return isWorkflowDoc(savedDoc.data) && getWorkflowBlock((savedDoc.data.desc as WorkflowDesc).workflow) !== undefined;
};

// A saved workflow as a simple page: no header, no tree, no tabs, no graph.
export const AppletPage = () => {
  const { projectName, docId } = useParams<{ projectName: string, docId: string }>();
  const currProject = useProjectStore(state => state.currProject);
  const getProject = useProjectStore(state => state.getProject);
  const projectNames = useProjectListStore(state => state.projectNames);
  // The values the user typed; they stay in the browser and are never saved.
  const [desc, setDesc] = useState<WorkflowDesc | undefined>(undefined);
  const [descDocId, setDescDocId] = useState<string | undefined>(undefined);

  // getProject builds a new object on every call, so keep one per loaded project.
  const project = useMemo(() => {
    return getProject();
  }, [currProject, getProject]);
  const projectLoaded = project?.name === projectName;
  const savedDoc = useMemo(() => {
    if (!project || !projectLoaded) {
      return undefined;
    }
    return project.allDocuments.find(d => d.docid === docId);
  }, [project, projectLoaded, docId]);

  // Started once per document, so a project reload does not drop typed values.
  useEffect(() => {
    if (savedDoc && descDocId !== docId && isShowableWorkflow(savedDoc)) {
      setDesc(savedDoc.data.desc as WorkflowDesc);
      setDescDocId(docId);
    }
  }, [savedDoc, descDocId, docId]);

  const workflowName = desc?.workflowName ?? savedDoc?.name ?? '';

  let status = AppletPageStatus.Ready;
  if (!project) {
    status = AppletPageStatus.Loading;
  } else if (!projectLoaded) {
    // A project in the list is still on its way; any other name does not exist.
    status = AppletPageStatus.NoProject;
    if (projectNames.some(p => p.name === projectName)) {
      status = AppletPageStatus.Loading;
    }
  } else if (!savedDoc) {
    status = AppletPageStatus.NoDocument;
  } else if (!isShowableWorkflow(savedDoc)) {
    status = AppletPageStatus.NotWorkflow;
  } else if (!desc || descDocId !== docId) {
    status = AppletPageStatus.Loading;
  }

  return (<>
    <FetchProjects urlProjectName={projectName} />
    <Box
      sx={{
        minHeight: '100vh',
        display: 'flex',
        flexDirection: 'column',
        gap: 2,
        p: 3,
      }}
    >
      {status !== AppletPageStatus.Ready && <AppletStatusMessage status={status} />}
      {status === AppletPageStatus.Ready && project && desc && savedDoc && (<>
        <Typography variant="h4">
          {workflowName}
        </Typography>
        <Box sx={{ maxWidth: '900px' }}>
          <AppletParamsForm desc={desc} setDesc={setDesc} />
        </Box>
        {/* No save is passed: the applet never saves the document. */}
        <Box sx={{ display: 'flex' }}>
          <RunWorkflowButton
            projectName={project.name}
            workflowName={workflowName}
            doc={{ ...savedDoc.data, desc }}
          />
        </Box>
        {/* A fixed height, so a long log scrolls inside its own box. */}
        <Paper variant="outlined" sx={{ height: '70vh', minHeight: '320px', display: 'flex', flexDirection: 'column' }}>
          <AppletRunLog workflowName={workflowName} />
        </Paper>
      </>)}
    </Box>
  </>);
};
