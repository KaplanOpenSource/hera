import { vi } from 'vitest';
import { render } from '@testing-library/react';

// ReactFlow Handles need the ReactFlow store, so stub them out.
vi.mock('@xyflow/react', () => ({
  Handle: ({ id, children }: { id: string, children?: any }) => <span data-handle-id={id}>{children}</span>,
  NodeResizer: () => null,
  Position: { Left: 'left', Right: 'right', Top: 'top', Bottom: 'bottom' },
  useUpdateNodeInternals: () => () => {},
}));

import { WorkflowFlowNode } from '../../src/components/workflow/WorkflowFlowNode';
import { NodeCatalogEntry } from '../../src/components/workflow/nodeCatalog';
import { NodeRunStatus } from '../../src/components/workflow/nodeRunStatus';
import { NodeParameterSource } from '../../src/shared/types';

export const catalog: NodeCatalogEntry[] = [
  {
    type: 'openFOAM.constant.g',
    parameters: [
      { name: 'x', is_required: true, source: NodeParameterSource.JsonForm },
      { name: 'y', is_required: true, source: NodeParameterSource.JsonForm },
      { name: 'z', is_required: true, source: NodeParameterSource.JsonForm },
    ],
  },
  { type: 'general.JinjaTransform', parameters: [] },
  { type: 'general.Out', parameters: [], outputs: [{ name: 'result', source: NodeParameterSource.Python }, { name: 'log', source: NodeParameterSource.Python }] },
];

// The editor shows only when `expanded`, so it starts open here.
export const renderNode = (node: any = {}, runStatus?: NodeRunStatus, expanded = true, takeSpace = false, hovered = false) => {
  const onRename = vi.fn();
  const onChange = vi.fn();
  const onIconClick = vi.fn();
  // The canvas passes the top-right icons in; the node only places them.
  const actionButtons = <button aria-label="an icon" onClick={onIconClick} />;
  render(
    <WorkflowFlowNode
      data={{ name: 'node1', node, catalog, onRename, onChange, runStatus, expanded, takeSpace, hovered, actionButtons }}
      selected={false}
      // The rest of NodeProps is unused by the component.
      {...({} as any)}
    />,
  );
  return { onRename, onChange, onIconClick };
};
