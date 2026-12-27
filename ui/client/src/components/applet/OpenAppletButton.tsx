import { AccountTreeOutlined } from '@mui/icons-material';
import { Badge, SxProps, Theme } from '@mui/material';
import { useMemo, useState } from 'react';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { WorkflowDesc } from '../../shared/types';
import { useProjectStore } from '../../stores/useProjectStore';
import { AppletsDialog } from './AppletsDialog';
import { appletsOfWorkflow } from './appletDocs';

const TITLE = 'Applets of this workflow';

// Opens the dialog that lists, opens and makes the applets of a workflow document.
export const OpenAppletButton = ({
  projectName,
  docId,
  isChanged,
  save,
  sx,
}: {
  projectName: string,
  docId: string,
  // True when the open document has unsaved edits.
  isChanged?: boolean,
  // Persists the current document; awaited before opening when saving is requested.
  save?: () => Promise<void>,
  sx?: SxProps<Theme>,
}) => {
  const [open, setOpen] = useState(false);
  const currProject = useProjectStore(state => state.currProject);
  const getProject = useProjectStore(state => state.getProject);

  // getProject builds a new object on every call, so keep one per loaded project.
  const workflowName = useMemo(() => {
    const doc = getProject()?.allDocuments.find(d => d.docid === docId);
    if (!doc) {
      return '';
    }
    return (doc.data.desc as WorkflowDesc).workflowName ?? doc.name;
  }, [currProject, getProject, docId]);
  const appletCount = useMemo(() => {
    const project = getProject();
    if (!project) {
      return 0;
    }
    return appletsOfWorkflow(project, docId).length;
  }, [currProject, getProject, docId]);

  return (
    <>
      <ButtonTooltip
        title={TITLE}
        aria-label={TITLE}
        onClick={() => setOpen(true)}
        sx={sx}
      >
        {/* Small, at the top right; hidden at zero. */}
        <Badge
          badgeContent={appletCount}
          color="primary"
          sx={{ '& .MuiBadge-badge': { fontSize: 9, height: 14, minWidth: 14, padding: '0 3px' } }}
        >
          <AccountTreeOutlined />
        </Badge>
      </ButtonTooltip>
      <AppletsDialog
        open={open}
        onClose={() => setOpen(false)}
        projectName={projectName}
        workflowDocId={docId}
        workflowName={workflowName}
        isChanged={isChanged}
        save={save}
      />
    </>
  );
};
