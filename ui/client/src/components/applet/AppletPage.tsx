import { Box } from '@mui/material';
import { useEffect, useMemo, useState } from 'react';
import { useParams } from 'react-router-dom';
import { FetchProjects } from '../../io/FetchProjects';
import { WorkflowDesc } from '../../shared/types';
import { getWorkflowBlock } from '../../shared/workflow';
import { useProjectListStore } from '../../stores/useProjectListStore';
import { useProjectStore } from '../../stores/useProjectStore';
import { AppletContent } from './AppletContent';
import { AppletPageStatus } from './AppletPageStatus';
import { AppletStatusMessage } from './AppletStatusMessage';
import { AppletDesc, workflowDocOfAddress } from './appletDocs';
import { appletWorkflowStatus, isShowableWorkflow } from './appletWorkflowStatus';
import { AppletLayout } from './layout/AppletLayout';
import { layoutForWorkflow } from './layout/appletLayouts';

// A saved workflow as a simple page: no header, no tree, no tabs, no graph.
export const AppletPage = () => {
  const { projectName, appletKey } = useParams<{ projectName: string, appletKey: string }>();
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
  const { workflowDoc: savedDoc, appletDoc } = useMemo(() => {
    if (!project || project.name !== projectName) {
      return { workflowDoc: undefined, appletDoc: undefined };
    }
    return workflowDocOfAddress(project, appletKey);
  }, [project, projectName, appletKey]);
  // The id of the document the address found, whether given by id or by name.
  const foundDocId = appletDoc?.docid ?? savedDoc?.docid;

  // Started once per document, so a project reload does not drop typed values.
  useEffect(() => {
    if (savedDoc && descDocId !== foundDocId && isShowableWorkflow(savedDoc)) {
      setDesc(savedDoc.data.desc as WorkflowDesc);
      setDescDocId(foundDocId);
    }
  }, [savedDoc, descDocId, foundDocId]);

  const workflowName = desc?.workflowName ?? savedDoc?.name ?? '';
  // An applet document shows its own name; the default applet shows the workflow name.
  let title = workflowName;
  if (appletDoc) {
    title = appletDoc.name;
  }
  const descStarted = desc !== undefined && descDocId === foundDocId;
  // Only an applet document with a layout is arranged; any other applet shows the plain list.
  const savedLayout = (appletDoc?.data.desc as AppletDesc | undefined)?.layout;
  const workflowValue = desc?.workflow;
  const layout = useMemo(() => {
    let fitted: AppletLayout | undefined = undefined;
    if (savedLayout) {
      fitted = layoutForWorkflow(savedLayout, getWorkflowBlock(workflowValue));
    }
    return fitted;
  }, [savedLayout, workflowValue]);
  const status = appletWorkflowStatus({ project, projectName, projectNames, savedDoc, descStarted });

  return (<>
    <FetchProjects urlProjectName={projectName} />
    <Box
      sx={{
        height: '100vh',
        boxSizing: 'border-box',
        overflow: 'hidden',
        display: 'flex',
        flexDirection: 'column',
        gap: 2,
        p: 3,
      }}
    >
      {status !== AppletPageStatus.Ready && <AppletStatusMessage status={status} />}
      {status === AppletPageStatus.Ready && projectName && savedDoc && desc && (
        <AppletContent
          projectName={projectName}
          workflowName={workflowName}
          title={title}
          savedDoc={savedDoc}
          desc={desc}
          setDesc={setDesc}
          layout={layout}
        />
      )}
    </Box>
  </>);
};
