import { Add } from "@mui/icons-material";
import {
  Autocomplete,
  Button,
  DialogActions,
  DialogContent,
  DialogTitle,
  Stack,
  TextField,
  ToggleButton,
  ToggleButtonGroup,
} from "@mui/material";
import { Collection, DocumentDesc, Toolkit, WorkflowDesc } from "../../shared/types";
import { useRef, useState } from "react";
import { ButtonDialog } from "../../elements/ButtonDialog";
import { TextProperty } from "../../elements/TextProperty";
import { useProjectStore } from "../../stores/useProjectStore";
import { useToolkitStore } from "../../stores/useToolkitStore";
import { SelectProperty } from "../../elements/SelectProperty";
import { documentApi } from "../../api/api";
import { NewDocument } from "../../api/DocumentApi";

const METADATA_CLASSES = [
  { name: 'Metadata.Measurements', collection: Collection.Measurements },
  { name: 'Metadata.Simulations', collection: Collection.Simulations },
  { name: 'Metadata.Cache', collection: Collection.Cache },
] as const;

const JSON_DICT = 'JSON_dict';

type MetadataCls = typeof METADATA_CLASSES[number];

const NO_TOOLKIT = '* No Toolkit *';

export enum DocKind {
  Document = 'Document',
  Agent = 'Agent',
  Notebook = 'Notebook',
  Workflow = 'Workflow',
}

const DOC_KINDS = Object.values(DocKind);

const getNextDefaultName = (kind: DocKind) => {
  const prefix = kind;
  const regex = new RegExp(`^${prefix}(\\d+)$`);
  const docs = useProjectStore.getState().getProject()?.documents ?? [];
  let max = 0;
  for (const doc of docs) {
    const match = doc.name.match(regex);
    if (match) {
      max = Math.max(max, parseInt(match[1], 10));
    }
  }
  return `${prefix}${max + 1}`;
};

export const AddDocumentButton = ({
  toolkit = undefined,
  onDocumentCreated,
  initialKind = DocKind.Document,
  title = 'Add document',
}: {
  toolkit?: Toolkit | undefined,
  onDocumentCreated?: (docOid: string) => void,
  initialKind?: DocKind,
  title?: string,
}) => {
  const { toolkits } = useToolkitStore();
  const [name, setName] = useState('');
  const [resource, setResource] = useState('');
  const [kind, setKind] = useState(initialKind);
  const [cls, setCls] = useState<MetadataCls>(METADATA_CLASSES[0]);
  const [chosenToolkit, setChosenToolkit] = useState<string | undefined>(toolkit?.toolkit);
  const { currProjectName, setCurrentProject } = useProjectStore();
  const inputRef = useRef();
  const closeRef = useRef<() => void>();

  const filesDir = useProjectStore.getState().getProject()?.configDocument?.data.desc.filesDirectory ?? '';

  const notebookResource = `${filesDir}/notebooks/${name}.ipynb`;
  // Where the workflow JSON is written on run. Default under filesDirectory so it
  // doesn't land in the process cwd (the repo root when run in Docker).
  const workflowResource = filesDir ? `${filesDir}/${name}.json` : `${name}.json`;

  // The fields each kind writes. Only the notebook asks the server for a file.
  const newDocument = (): NewDocument => {
    const desc: DocumentDesc = { datasourceName: name };
    if (chosenToolkit) {
      desc.toolkit = chosenToolkit;
    }
    if (kind === DocKind.Notebook) {
      return {
        projectName: currProjectName,
        collection: Collection.Cache,
        type: 'notebook',
        resource: notebookResource,
        dataFormat: JSON_DICT,
        desc,
        notebook: { toolkitNames: useToolkitStore.getState().getProjectToolkitKeys() },
      };
    }
    if (kind === DocKind.Agent) {
      return {
        projectName: currProjectName,
        collection: cls.collection,
        type: 'ToolkitDataSource',
        resource: { effects: {} },
        dataFormat: JSON_DICT,
        desc,
      };
    }
    if (kind === DocKind.Workflow) {
      // A Hermes workflow is a Simulations document holding an (initially empty)
      // workflow block under desc.workflow; resource is the optional export path.
      return {
        projectName: currProjectName,
        collection: Collection.Simulations,
        type: 'hermesWorkflow',
        resource: workflowResource,
        dataFormat: JSON_DICT,
        desc: {
          ...desc,
          workflowName: name,
          workflow: { workflow: { solver: '', nodeList: [], nodes: {} } },
          // The parameters index, kept in sync with the workflow; empty at creation.
          parameters: {},
        } as WorkflowDesc,
      };
    }
    return {
      projectName: currProjectName,
      collection: cls.collection,
      resource,
      desc,
    };
  }

  const doAddDoc = async () => {
    const created = await documentApi.create(newDocument(), `add document ${name}`);
    if (!created) {
      return;
    }
    setCurrentProject(created.project);
    if (created.addedDocId) {
      onDocumentCreated?.(created.addedDocId);
    }
  }

  return (
    <ButtonDialog
      icon={
        <Stack direction={'row'} alignItems={'center'} spacing={0.5}>
          <Add fontSize="small" />
        </Stack>
      }
      button
      title={title}
      onOpen={() => {
        setName(getNextDefaultName(initialKind));
        setResource('');
        setKind(initialKind);
        setTimeout(() => (inputRef.current as any)?.select(), 0)
      }}
      dialogProps={{
        onClick: (e) => e.stopPropagation(),
        onKeyDown: (e) => {
          if (e.code === 'Enter') {
            doAddDoc();
            closeRef.current?.();
          }
        },
      }}
      closeRef={closeRef}
    >
      {(close) => (
        <>
          <DialogTitle>Add Document</DialogTitle>
          <DialogContent>
            <ToggleButtonGroup
              exclusive
              size="small"
              value={kind}
              onChange={(_e, v) => {
                if (v === null) return;
                const newKind = v as DocKind;
                setKind(newKind);
                setName(getNextDefaultName(newKind));
                if (newKind !== DocKind.Document) {
                  setChosenToolkit(undefined);
                }
                setTimeout(() => (inputRef.current as any)?.select(), 0);
              }}
              sx={{ mb: 1 }}
            >
              {DOC_KINDS.map(k => (
                <ToggleButton key={k} value={k}>{k}</ToggleButton>
              ))}
            </ToggleButtonGroup>
            <TextProperty
              inputRef={inputRef}
              autoFocus
              required
              margin="dense"
              label="Name"
              fullWidth
              value={name}
              setValue={v => setName(v)}
            />
            <TextProperty
              margin="dense"
              label="Resource"
              fullWidth
              value={kind === DocKind.Notebook ? notebookResource : kind === DocKind.Workflow ? workflowResource : resource}
              setValue={v => setResource(v)}
              disabled={kind !== DocKind.Document}
              helperText={kind === DocKind.Notebook ? 'If a notebook file already exists at this path, it will be used as-is. Otherwise, a new empty notebook will be created.' : undefined}
            />
            {kind === DocKind.Document && (
              <Stack
                direction={'column'}
                spacing={2}
                justifyItems={'flex-start'}
                alignItems={'flex-start'}
                mt={2}
              >
                <SelectProperty
                  label="Class"
                  value={cls.name}
                  setValue={(v) => setCls(METADATA_CLASSES.find(c => c.name === v)!)}
                  menuItems={METADATA_CLASSES.map(c => ({ name: c.name }))}
                />
                <Autocomplete
                  size="small"
                  disableClearable
                  style={{ minWidth: '200px' }}
                  options={[NO_TOOLKIT, ...toolkits.map(t => t.toolkit)]}
                  value={chosenToolkit || NO_TOOLKIT}
                  onChange={(_e, v) => setChosenToolkit(v === NO_TOOLKIT ? undefined : v)}
                  renderInput={(params) => <TextField {...params} label="Toolkit" />}
                  slotProps={{
                    popper: { placement: 'bottom-start', modifiers: [{ name: 'flip', enabled: false }] },
                    listbox: { style: { maxHeight: '250px' } },
                  }}
                />
              </Stack>
            )}
          </DialogContent>
          <DialogActions>
            <Button onClick={close}>
              Cancel
            </Button>
            <Button onClick={() => {
              doAddDoc();
              close();
            }}>
              Add Document
            </Button>
          </DialogActions>
        </>
      )}
    </ButtonDialog>
  )
}