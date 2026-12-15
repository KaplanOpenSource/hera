import { describe, it, expect, vi, afterEach } from 'vitest';
import { cleanup, fireEvent, render, screen } from '@testing-library/react';
import { AppletItemKind, AppletLayout, AppletTextSize } from '../src/components/applet/layout/AppletLayout';
import { AppletLayoutView } from '../src/components/applet/layout/AppletLayoutView';
import { WorkflowDesc } from '../src/shared/types';

const makeDesc = (): WorkflowDesc => {
  return {
    workflowName: 'Flow',
    workflow: {
      nodeList: ['Parameters'],
      nodes: {
        Parameters: { type: 'general.Parameters', Execution: { input_parameters: { OFversion: 'of10', hidden_one: 'secret' } } },
      },
    },
  };
};

const LAYOUT: AppletLayout = {
  items: [
    { id: 'title', kind: AppletItemKind.Title, x: 0, y: 0, w: 12, h: 1 },
    { id: 'p1', kind: AppletItemKind.Param, nodeName: 'Parameters', path: 'OFversion', x: 0, y: 1, w: 6, h: 1 },
    { id: 'p2', kind: AppletItemKind.Param, nodeName: 'Parameters', path: 'hidden_one', x: 6, y: 1, w: 6, h: 1, hidden: true },
    { id: 't1', kind: AppletItemKind.Text, text: 'Small words', size: AppletTextSize.Small, x: 0, y: 2, w: 4, h: 1 },
    { id: 't2', kind: AppletItemKind.Text, text: 'Normal\nwords', size: AppletTextSize.Normal, x: 4, y: 2, w: 4, h: 1 },
    { id: 't3', kind: AppletItemKind.Text, text: 'Big words', size: AppletTextSize.Heading, x: 8, y: 2, w: 4, h: 1 },
  ],
};

afterEach(() => {
  cleanup();
});

describe('AppletLayoutView', () => {
  it('shows the title as a heading', () => {
    render(<AppletLayoutView layout={LAYOUT} title="My applet" desc={makeDesc()} setDesc={() => {}} />);

    expect(screen.getByRole('heading', { name: 'My applet' })).toBeTruthy();
  });

  it('shows a parameter that can be typed in', () => {
    const setDesc = vi.fn();
    render(<AppletLayoutView layout={LAYOUT} title="My applet" desc={makeDesc()} setDesc={setDesc} />);

    fireEvent.change(screen.getByDisplayValue('of10'), { target: { value: 'of11' } });

    expect(setDesc).toHaveBeenCalledTimes(1);
    const newDesc = setDesc.mock.calls[0][0] as WorkflowDesc;
    expect((newDesc.workflow as any).nodes.Parameters.Execution.input_parameters.OFversion).toBe('of11');
  });

  it('shows a text in each size, keeping line breaks', () => {
    render(<AppletLayoutView layout={LAYOUT} title="My applet" desc={makeDesc()} setDesc={() => {}} />);

    expect(screen.getByText('Small words').className).toContain('MuiTypography-body2');
    const normal = screen.getByText((_, element) => element?.textContent === 'Normal\nwords' && element.tagName === 'P');
    expect(normal.className).toContain('MuiTypography-body1');
    expect(screen.getByRole('heading', { name: 'Big words' }).className).toContain('MuiTypography-h6');
  });

  it('shows the author label of a parameter instead of its own name', () => {
    const layout: AppletLayout = { items: [{ ...LAYOUT.items[1], label: 'Solver version' }] };
    render(<AppletLayoutView layout={layout} title="My applet" desc={makeDesc()} setDesc={() => {}} />);

    expect(screen.getByText('Solver version')).toBeTruthy();
    expect(screen.queryByText('O Fversion')).toBeNull();
    expect(screen.getByRole('group', { name: 'Solver version' })).toBeTruthy();
  });

  it('shows the own name of a parameter with no label', () => {
    render(<AppletLayoutView layout={LAYOUT} title="My applet" desc={makeDesc()} setDesc={() => {}} />);

    expect(screen.getByText('O Fversion')).toBeTruthy();
  });

  it('does not show a hidden item', () => {
    render(<AppletLayoutView layout={LAYOUT} title="My applet" desc={makeDesc()} setDesc={() => {}} />);

    expect(screen.queryByDisplayValue('secret')).toBeNull();
    expect(screen.queryByText('Hidden One')).toBeNull();
  });

  it('cannot be moved or resized', () => {
    const { container } = render(<AppletLayoutView layout={LAYOUT} title="My applet" desc={makeDesc()} setDesc={() => {}} />);

    expect(container.querySelectorAll('.react-grid-item').length).toBe(5);
    expect(container.querySelectorAll('.react-resizable-handle').length).toBe(0);
    expect(container.querySelector('.react-draggable')).toBeNull();
  });
});
