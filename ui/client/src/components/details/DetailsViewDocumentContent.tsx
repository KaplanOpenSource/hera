import { Close, Done } from '@mui/icons-material';
import { Box, Divider, Stack, Typography } from '@mui/material';
import { SimpleTreeView } from '@mui/x-tree-view';
import { useEffect, useState } from 'react';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { DocumentObj } from '../../objects/ProjectObj';
import { AgentConfig } from '../../shared/AgentConfig';
import { classifyDocument } from '../../shared/tabKind';
import { DocumentKindIcon } from '../project/DocumentKindIcon';
import { DATA_FORMAT_FIELD, DESC_FIELD, FORBIDDEN_FIELDS } from '../../shared/constants';
import { ProjectDocument, WorkflowDesc } from '../../shared/types';
import { getWorkflowSolver, isWorkflowDoc, setWorkflowSolver } from '../../shared/workflow';
import { copyOnly, copyWithout, reorderEntries } from '../../utils/utils';
import { AgentConfigEditor } from '../agents/AgentConfigEditor';
import { AppletWorkflowButton } from '../applet/AppletWorkflowButton';
import { AppletDesc, isAppletDoc } from '../applet/appletDocs';
import { OpenAppletButton } from '../applet/OpenAppletButton';
import { OpenAppletPageButton } from '../applet/OpenAppletPageButton';
import { AppletLayoutEditor } from '../applet/layout/AppletLayoutEditor';
import { RunWorkflowButton } from '../workflow/RunWorkflowButton';
import { DeleteDocumentButton } from './DeleteDocumentButton';
import { DetailsViewDocumentHeader } from './DetailsViewDocumentHeader';
import { RawViewToggle } from './RawViewToggle';
import { DetailsViewItem, keyForDetailsViewItem } from './DetailsViewItem';
import { useShownDoc } from './useShownDoc';

const HIDE_ON_DESC = ['datasourceName', 'toolkit', 'version'];
const isAgentConfigDoc = (doc: ProjectDocument) => {
  return doc && typeof doc?.resource === 'object' && doc?.resource.effects !== undefined;
}

export const DetailsViewDocumentContent = ({
  doc,
}: {
  doc: DocumentObj,
}) => {
  const { shownDoc, setShownDoc, saveShownDoc } = useShownDoc(doc);
  const isAgent = isAgentConfigDoc(shownDoc);
  const isWorkflow = isWorkflowDoc(shownDoc);

  // OFF: the document's specialized view (agent/workflow editor, or the formulated
  // field tree). ON: the raw stored document with nothing hidden.
  const [rawView, setRawView] = useState(false);

  // Open each document in its specialized (non-raw) view.
  useEffect(() => {
    setRawView(false);
  }, [doc.docid]);

  const showFormulated = !rawView;
  const showAgentConfig = !rawView && isAgent;
  const showWorkflow = !rawView && isWorkflow;
  const showAppletLayout = !rawView && isAppletDoc(doc);

  // The agent/workflow editors render the payload directly, so the unchangeable
  // meta fields move to the header (read-only) and are hidden from the editable
  // tree. Agent also hides resource (it IS the agent config); the workflow's
  // resource is a separate export path, so it stays editable.
  const showKindEditor = showAgentConfig || showWorkflow;
  let headerHiddenFields: string[] = [];
  if (showAgentConfig) {
    headerHiddenFields = ['resource', 'type', DATA_FORMAT_FIELD];
  } else if (showWorkflow) {
    headerHiddenFields = ['type', DATA_FORMAT_FIELD];
  }

  const isChanged = JSON.stringify(doc.data) !== JSON.stringify(shownDoc);
  return (
    <>
      <Stack direction={'row'} spacing={0.5} alignItems={'center'} justifyItems={'center'}>
        <DocumentKindIcon kind={classifyDocument(doc)} sx={{ color: 'text.secondary', mr: 1 }} />
        <Typography variant='h6' sx={{ marginRight: 1 }}>
          {doc.isConfig ? doc.project.name + ' config' : doc.name}
        </Typography>
        {isWorkflow && (
          <RunWorkflowButton
            projectName={doc.project.name}
            workflowName={(shownDoc.desc as WorkflowDesc).workflowName ?? doc.name}
            doc={shownDoc}
            isChanged={isChanged}
            save={saveShownDoc}
          />
        )}
        {isWorkflow && (
          <OpenAppletButton
            projectName={doc.project.name}
            docId={doc.docid}
            isChanged={isChanged}
            save={saveShownDoc}
          />
        )}
        {isAppletDoc(doc) && <OpenAppletPageButton projectName={doc.project.name} appletKey={doc.name} />}
        {isAppletDoc(doc) && <AppletWorkflowButton workflowDocId={(doc.data.desc as AppletDesc).workflowDocId} />}
        {isChanged
          ? (<>
            <ButtonTooltip
              title='Update Document'
              onClick={saveShownDoc}
            >
              <Done />
            </ButtonTooltip>
            <ButtonTooltip
              title='Revert Document'
              onClick={() => setShownDoc(JSON.parse(JSON.stringify(doc.data)))}
            >
              <Close />
            </ButtonTooltip>
          </>)
          : null}
        <Box sx={{ flexGrow: 1 }} />
        <RawViewToggle rawView={rawView} setRawView={setRawView} />
        <Divider orientation='vertical' flexItem sx={{ mx: 0.5 }} />
        <DeleteDocumentButton
          document={doc.data}
          displayName={doc.isConfig ? doc.project.name + ' config' : doc.name}
          isConfig={doc.isConfig}
        />
      </Stack>
      <DetailsViewDocumentHeader
        docid={doc.docid}
        shownDoc={shownDoc}
        setShownDoc={setShownDoc}
        showFormulated={showFormulated}
        extraFields={!showKindEditor
          ? []
          : [
            { name: 'type', value: shownDoc.type },
            { name: DATA_FORMAT_FIELD, value: shownDoc.dataFormat },
          ]
        }
      />
      <SimpleTreeView
          defaultExpandedItems={[keyForDetailsViewItem(DESC_FIELD), keyForDetailsViewItem('resource')]}
          // Rows are near-symmetric now, so the chevron needs only a tiny nudge up
          // to line up with the name (required rows still reserve room below).
          sx={{ '& .MuiTreeItem-iconContainer': { transform: 'translateY(-1px)' } }}
        >
          {reorderEntries(Object.entries(shownDoc), [DESC_FIELD, 'resource']).map(([k, v]) => {
          if (FORBIDDEN_FIELDS.includes(k)) {
            return null;
          }
          if (headerHiddenFields.includes(k)) {
            return null;
          }
          const hideOnDesc = showFormulated && k === DESC_FIELD;
          let descHideFields = showWorkflow ? [...HIDE_ON_DESC, 'workflow', 'parameters'] : HIDE_ON_DESC;
          if (showAppletLayout) {
            descHideFields = [...HIDE_ON_DESC, 'layout'];
          }
          return (
            <DetailsViewItem
              key={k}
              itemKey={k}
              itemValue={!hideOnDesc ? v : copyWithout(v, descHideFields)}
              parentKey={undefined}
              setItemValue={newVal => {
                if (!hideOnDesc) {
                  setShownDoc({ ...shownDoc, [k]: newVal });
                } else {
                  // Rebuild from newVal (honors deletions) + only the hidden fields; merging over the full old desc would re-add deleted keys.
                  setShownDoc({ ...shownDoc, desc: { ...newVal, ...copyOnly(shownDoc.desc, descHideFields) } });
                }
              }}
            />
          );
        })}
        {showWorkflow && (
          <DetailsViewItem
            itemKey="solver"
            itemValue={getWorkflowSolver((shownDoc.desc as WorkflowDesc).workflow)}
            parentKey={undefined}
            setItemValue={newVal => setShownDoc({
              ...shownDoc,
              desc: { ...shownDoc.desc, workflow: setWorkflowSolver((shownDoc.desc as WorkflowDesc).workflow, newVal) } as WorkflowDesc,
            })}
          />
        )}
        </SimpleTreeView>
      {showAgentConfig
        ? (
          <AgentConfigEditor
            agentResource={shownDoc.resource as AgentConfig}
            setAgentResource={newVal => setShownDoc({ ...shownDoc, resource: newVal })}
          />
        )
        : null
      }
      {showAppletLayout && (
        <AppletLayoutEditor
          appletDesc={shownDoc.desc as AppletDesc}
          setAppletDesc={newVal => setShownDoc({ ...shownDoc, desc: newVal })}
        />
      )}
    </>
  );
}
