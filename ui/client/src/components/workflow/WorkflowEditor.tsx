import { Box, Typography } from '@mui/material';
import { ReactNode, useEffect, useState } from 'react';
import { WorkflowBlock, WorkflowData, WorkflowDesc, WorkflowNode } from '../../shared/types';
import { getWorkflowBlock, isTopLevelBlock, normalizeRequires } from '../../shared/workflow';
import { useWorkflowFocusStore } from '../../stores/useWorkflowFocusStore';
import { shownRun, useWorkflowRunStore, WorkflowRunStatus } from '../../stores/useWorkflowRunStore';
import { mapStrings } from '../../utils/mapStrings';
import { knownKinds } from './references/knownKinds';
import { nodeRunStatuses } from './nodeRunStatus';
import { nodeNameFromTask } from './taskNodeName';
import { NodeCatalogReader, useNodeCatalog } from './useNodeCatalog';
import { WorkflowGraphWrapper } from './WorkflowGraph';
import { WorkflowPastRunBanner } from './WorkflowPastRunBanner';

// Returns the node's `requires` with oldName replaced by newName, preserving
// its single-name / list shape (or undefined when the node had no requires).
const normalizeRenamed = (requires: string | string[] | undefined, oldName: string, newName: string): string | string[] | undefined => {
  if (requires === undefined) {
    return undefined;
  }
  if (Array.isArray(requires)) {
    return requires.map(r => (r === oldName ? newName : r));
  }
  return requires === oldName ? newName : requires;
};

// Editor for a Hermes workflow document. Shows the solver and a node graph
// (edges from each node's `requires`); selecting a node opens it for editing.
export const WorkflowEditor = ({
  workflow,
  setWorkflow,
  actionButtons,
  workflowName,
  isChanged,
  readOnly: readOnlyProp,
}: {
  workflow?: WorkflowData,
  setWorkflow: (workflow: WorkflowData) => void,
  actionButtons?: ReactNode,
  // Set on the canvas tab, so the output tab can point this editor at a node.
  workflowName?: string,
  // The shown doc has unsaved edits.
  isChanged?: boolean,
  // Shows the graph without edits, as the applet page does.
  readOnly?: boolean,
}) => {
  const [selectedNode, setSelectedNode] = useState<string | undefined>(undefined);
  const catalog = useNodeCatalog(s => s.catalog);

  // A picked past run with a saved doc shows the graph it ran, read-only.
  const oldRun = useWorkflowRunStore(s => (workflowName ? s.oldRuns[workflowName] : undefined));
  const showLatestRun = useWorkflowRunStore(s => s.showLatestRun);
  const pastDoc = oldRun?.doc;
  const readOnly = Boolean(pastDoc) || Boolean(readOnlyProp);
  let shownWorkflow = workflow;
  if (pastDoc) {
    shownWorkflow = (pastDoc.desc as WorkflowDesc).workflow;
  }
  const block = getWorkflowBlock(shownWorkflow);

  // Copy the past run's graph into the open workflow, unsaved, and leave read-only mode.
  const restorePastGraph = () => {
    if (!shownWorkflow) {
      console.error(`restorePastGraph: the past run of "${workflowName}" has no workflow`);
      return;
    }
    setWorkflow(shownWorkflow);
    showLatestRun(workflowName!);
  };

  // Preserve the original nesting (the block may be wrapped in an extra
  // { workflow: {...} } level) when writing edits back.
  const setBlock = (newBlock: WorkflowBlock) => {
    if (readOnly) {
      return;
    }
    setWorkflow(isTopLevelBlock(workflow) ? newBlock : { ...workflow, workflow: newBlock });
  };

  const setNode = (name: string, node: WorkflowNode) => {
    setBlock({ ...block, nodes: { ...block?.nodes, [name]: node } });
  };

  const nodeNames = block?.nodeList?.length
    ? block.nodeList
    : Object.keys(block?.nodes ?? {});

  // The output tab names a Luigi task; map it back to this workflow's node.
  const storeFocus = useWorkflowFocusStore(s => s.focus);
  const hoverNode = useWorkflowFocusStore(s => s.hoverNode);
  const focusName = storeFocus && storeFocus.workflowName === workflowName
    ? nodeNameFromTask(storeFocus.nodeName, nodeNames)
    : undefined;
  const focus = focusName ? { nodeName: focusName, seq: storeFocus!.seq } : undefined;
  useEffect(() => {
    if (focusName) {
      setSelectedNode(focusName);
    }
  }, [focusName, storeFocus?.seq]);

  // A node picked from the canvas's node list goes through the same focus store
  // the output tab uses, so the canvas centres on it the same way.
  const focusNodeInStore = useWorkflowFocusStore(s => s.focusNode);
  const pickNode = (name: string) => {
    setSelectedNode(name);
    if (workflowName) {
      focusNodeInStore(workflowName, name);
    }
  };

  // How each node did in the shown run (latest or picked old), so the canvas can outline them.
  const run = useWorkflowRunStore(s => (workflowName ? shownRun(s, workflowName) : undefined));
  const nodeStatuses = nodeRunStatuses({
    chunks: run?.chunks ?? [],
    nodeNames,
    runFinished: Boolean(run) && run!.status !== WorkflowRunStatus.Running,
    runStopped: run?.status === WorkflowRunStatus.Stopped,
  });

  const uniqueNodeName = (): string => {
    let i = nodeNames.length + 1;
    let name = `node${i}`;
    while (nodeNames.includes(name)) {
      i += 1;
      name = `node${i}`;
    }
    return name;
  };

  const addNode = () => {
    const name = uniqueNodeName();
    setBlock({
      ...block,
      nodeList: [...nodeNames, name],
      nodes: { ...block?.nodes, [name]: { type: '', Execution: { input_parameters: {} } } },
    });
    setSelectedNode(name);
  };

  // Rename a node: update its key, the node list, and any `requires` references.
  const renameNode = (oldName: string, newName: string) => {
    const name = newName.trim();
    if (!name || name === oldName || nodeNames.includes(name)) {
      return;
    }
    const oldNodes = block?.nodes ?? {};
    const nodes: { [name: string]: WorkflowNode } = {};
    for (const key of Object.keys(oldNodes)) {
      const node = oldNodes[key];
      const requires = normalizeRenamed(node.requires, oldName, name);
      nodes[key === oldName ? name : key] = requires === undefined ? node : { ...node, requires };
    }
    const renamed = mapStrings(nodes, text => knownKinds.renamedNode(text, oldName, name));
    setBlock({ ...block, nodeList: nodeNames.map(n => (n === oldName ? name : n)), nodes: renamed });
    if (selectedNode === oldName) {
      setSelectedNode(name);
    }
  };

  // Replace the whole workflow with a starter template's block. Project-name
  // fill and parameter sync happen in the shared normalize step on write.
  const applyTemplate = (templateBlock: WorkflowBlock) => {
    setBlock(templateBlock);
    setSelectedNode(undefined);
  };

  const deleteNode = (name: string) => {
    const nodes = { ...block?.nodes };
    delete nodes[name];
    setBlock({ ...block, nodeList: nodeNames.filter(n => n !== name), nodes });
    if (selectedNode === name) {
      setSelectedNode(undefined);
    }
  };

  // Add/remove a requires edge (source must run before target).
  const addRequire = (source: string, target: string) => {
    const node = block?.nodes?.[target];
    if (!node) {
      return;
    }
    const current = normalizeRequires(node.requires);
    if (current.includes(source)) {
      return;
    }
    setNode(target, { ...node, requires: [...current, source] });
  };

  const removeRequire = (source: string, target: string) => {
    const node = block?.nodes?.[target];
    if (!node) {
      return;
    }
    const requires = normalizeRequires(node.requires).filter(r => r !== source);
    const { requires: _drop, ...rest } = node;
    setNode(target, requires.length > 0 ? { ...rest, requires } : rest);
  };

  return (
    <Box sx={{ flex: 1, display: 'flex', flexDirection: 'column', minHeight: 0 }}>
      <NodeCatalogReader />
      {oldRun && pastDoc && (
        <WorkflowPastRunBanner
          startTime={oldRun.startTime}
          hasUnsavedEdits={Boolean(isChanged)}
          onRestore={restorePastGraph}
          onBack={() => showLatestRun(workflowName!)}
        />
      )}
      {!block
        ? <Typography color="text.secondary">No workflow found in this document.</Typography>
        : (
          <>
            <WorkflowGraphWrapper
              catalog={catalog}
              nodeNames={nodeNames}
              nodes={block.nodes ?? {}}
              selectedNode={selectedNode}
              nodeStatuses={nodeStatuses}
              focus={focus}
              onHoverNode={name => workflowName && hoverNode(workflowName, name ?? null)}
              onPickNode={pickNode}
              actionButtons={actionButtons}
              onSelectNode={setSelectedNode}
              onAddNode={addNode}
              onApplyTemplate={applyTemplate}
              onRenameNode={renameNode}
              onSetNode={setNode}
              onAddRequire={addRequire}
              onRemoveRequire={removeRequire}
              onDeleteNode={deleteNode}
              readOnly={readOnly}
            />
          </>
        )
      }
    </Box>
  );
};
