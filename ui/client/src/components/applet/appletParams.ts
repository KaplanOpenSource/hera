import { WorkflowBlock, WorkflowDesc } from '../../shared/types';
import { getWorkflowBlock, isTopLevelBlock } from '../../shared/workflow';
import { syncParameters } from '../../shared/workflowMutators/mutators/SyncParametersMutator';
import { friendlyParamName } from '../workflow/friendlyParamName';
import { paramPathOf } from '../workflow/paramPath';
import { nodeWithParamValue } from '../workflow/workflowNodeEdits';

// Node type whose input parameters an applet shows as its form.
export const PARAMETERS_NODE_TYPE = 'general.Parameters';

// Names of the general.Parameters nodes, in nodeList order.
export const parametersNodeNames = (block?: WorkflowBlock): string[] => {
  const nodes = block?.nodes ?? {};
  const names = block?.nodeList ?? Object.keys(nodes);
  const found: string[] = [];
  for (const name of names) {
    if (nodes[name]?.type === PARAMETERS_NODE_TYPE) {
      found.push(name);
    }
  }
  return found;
};

// A reference such as {node.output.x} or {#moduleName}; the applet shows it locked.
export const isLockedValue = (value: any): boolean => {
  return typeof value === 'string' && value.includes('{');
};

// One value to show in the form, and where it sits in the node's parameters.
export interface AppletParamLeaf {
  path: string;
  label: string;
  value: any;
}

// Every single value inside `params`, however deeply nested, in stored order.
export const paramLeavesOf = (params: { [key: string]: any }): AppletParamLeaf[] => {
  const found: AppletParamLeaf[] = [];
  const walk = (value: any, segments: string[]): void => {
    if (Array.isArray(value)) {
      value.forEach((item, index) => walk(item, [...segments, String(index)]));
      return;
    }
    if (value !== null && typeof value === 'object') {
      Object.entries(value).forEach(([key, item]) => walk(item, [...segments, key]));
      return;
    }
    const label = segments.map(segment => friendlyParamName(segment)).join(' / ');
    found.push({ path: paramPathOf(segments), label, value });
  };
  Object.entries(params).forEach(([key, value]) => walk(value, [key]));
  return found;
};

// The desc with one parameter value set, keeping the workflow's nesting.
export const descWithParamValue = (
  desc: WorkflowDesc,
  nodeName: string,
  path: string,
  value: any,
): WorkflowDesc => {
  const workflow = desc.workflow;
  const block = getWorkflowBlock(workflow);
  const node = block?.nodes?.[nodeName];
  if (!block || !node) {
    return desc;
  }
  const newBlock: WorkflowBlock = {
    ...block,
    nodes: { ...block.nodes, [nodeName]: nodeWithParamValue(node, path, value) },
  };
  if (isTopLevelBlock(workflow)) {
    return syncParameters({ ...desc, workflow: newBlock });
  }
  return syncParameters({ ...desc, workflow: { ...workflow, workflow: newBlock } });
};
