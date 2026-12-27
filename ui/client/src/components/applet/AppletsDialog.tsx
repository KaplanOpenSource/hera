import { Add } from '@mui/icons-material';
import {
  Box,
  Button,
  Checkbox,
  Dialog,
  DialogActions,
  DialogContent,
  DialogTitle,
  FormControlLabel,
  TextField,
} from '@mui/material';
import { useMemo, useState } from 'react';
import { documentApi } from '../../api/api';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { useProjectStore } from '../../stores/useProjectStore';
import { useViewSettingsStore } from '../../stores/useViewSettingsStore';
import { AppletsDialogRow } from './AppletsDialogRow';
import { appletAddressKey, appletNameUsed, appletsOfWorkflow, newAppletDocument } from './appletDocs';

// Lists the applets of a workflow, opens them, and makes new ones.
export const AppletsDialog = ({
  open,
  onClose,
  projectName,
  workflowDocId,
  workflowName,
  isChanged,
  save,
}: {
  open: boolean,
  onClose: () => void,
  projectName: string,
  workflowDocId: string,
  workflowName: string,
  // True when the open workflow has unsaved edits.
  isChanged?: boolean,
  // Persists the workflow; awaited before opening when saving is asked.
  save?: () => Promise<void>,
}) => {
  const [newName, setNewName] = useState('');
  const currProject = useProjectStore(state => state.currProject);
  const getProject = useProjectStore(state => state.getProject);
  const setCurrentProject = useProjectStore(state => state.setCurrentProject);
  const saveBeforeOpen = useViewSettingsStore(state => state.viewSettings.alwaysSaveBeforeRun);
  const setViewSettings = useViewSettingsStore(state => state.setViewSettings);

  // getProject builds a new object on every call, so keep one per loaded project.
  const project = useMemo(() => {
    return getProject();
  }, [currProject, getProject]);
  const applets = useMemo(() => {
    if (!project) {
      return [];
    }
    return appletsOfWorkflow(project, workflowDocId);
  }, [project, workflowDocId]);

  const trimmedName = newName.trim();
  // An applet name is its address, so it must be unique in the whole project.
  const nameUsed = project !== null && appletNameUsed(project, trimmedName);
  const canCreate = trimmedName !== '' && !nameUsed;
  const saveFirst = saveBeforeOpen && Boolean(save) && Boolean(isChanged);

  const doCreate = async () => {
    const created = await documentApi.create(newAppletDocument(projectName, trimmedName, workflowDocId), `add applet ${trimmedName}`);
    if (!created) {
      return;
    }
    setCurrentProject(created.project);
    setNewName('');
  };

  return (
    <Dialog open={open} onClose={onClose} fullWidth maxWidth="sm">
      <DialogTitle>
        Applets of {workflowName}
      </DialogTitle>
      <DialogContent>
        <AppletsDialogRow
          projectName={projectName}
          docId={workflowDocId}
          appletKey={workflowDocId}
          name="Default"
          canDelete={false}
          saveFirst={saveFirst}
          save={save}
          onShown={onClose}
        />
        {applets.map(applet => (
          <AppletsDialogRow
            key={applet.docid}
            projectName={projectName}
            docId={applet.docid}
            appletKey={appletAddressKey(applet)}
            name={applet.name}
            canDelete={true}
            saveFirst={saveFirst}
            save={save}
            onShown={onClose}
          />
        ))}
        <Box sx={{ display: 'flex', alignItems: 'center', gap: 1, mt: 2 }}>
          <TextField
            size="small"
            label="New applet name"
            value={newName}
            onChange={e => setNewName(e.target.value)}
            sx={{ flex: 1 }}
          />
          <ButtonTooltip title="Create the applet" aria-label="Create the applet" onClick={doCreate} disabled={!canCreate}>
            <Add />
          </ButtonTooltip>
        </Box>
        {save && (
          <FormControlLabel
            sx={{ mt: 1 }}
            control={
              <Checkbox
                checked={saveBeforeOpen}
                onChange={e => setViewSettings({ alwaysSaveBeforeRun: e.target.checked })}
              />
            }
            label="Save the workflow before opening"
          />
        )}
      </DialogContent>
      <DialogActions>
        <Button onClick={onClose}>
          Close
        </Button>
      </DialogActions>
    </Dialog>
  );
};
