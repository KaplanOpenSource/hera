import { describe, it, expect, afterEach, beforeEach } from 'vitest';
import { render, screen, cleanup } from '@testing-library/react';
import { AppletRunLog } from '../src/components/applet/AppletRunLog';
import { useWorkflowRunStore, WorkflowRunStatus } from '../src/stores/useWorkflowRunStore';

const setRun = (status: WorkflowRunStatus, error: string, chunks: { name: string, text: string }[]) => {
  useWorkflowRunStore.setState({ runs: { w: { token: 't', status, error, chunks } } });
};

beforeEach(() => {
  useWorkflowRunStore.setState({ runs: {}, oldRuns: {} });
});

afterEach(() => {
  cleanup();
});

describe('AppletRunLog', () => {
  it('shows a neutral line when there is no run yet', () => {
    render(<AppletRunLog workflowName="w" />);

    expect(screen.getByText('No run yet.')).toBeTruthy();
  });

  it('ignores a run of another workflow', () => {
    setRun(WorkflowRunStatus.Done, '', [{ name: '__between__', text: 'other workflow line' }]);
    render(<AppletRunLog workflowName="other" />);

    expect(screen.getByText('No run yet.')).toBeTruthy();
    expect(screen.queryByText('other workflow line')).toBeNull();
  });

  it('shows the chunks of a running run with a running hint', () => {
    setRun(WorkflowRunStatus.Running, '', [{ name: '__preamble__', text: 'partial line while running' }]);
    render(<AppletRunLog workflowName="w" />);

    expect(screen.getByText('Running…')).toBeTruthy();
    expect(screen.getByText('partial line while running')).toBeTruthy();
  });

  it('shows the chunks of a finished run', () => {
    setRun(WorkflowRunStatus.Done, '', [{ name: '__between__', text: 'final output line' }]);
    render(<AppletRunLog workflowName="w" />);

    expect(screen.queryByText('Running…')).toBeNull();
    expect(screen.getByText('final output line')).toBeTruthy();
  });

  it('shows the error of a failed run', () => {
    setRun(WorkflowRunStatus.Error, 'it broke', [{ name: '__between__', text: 'log that led to the failure' }]);
    render(<AppletRunLog workflowName="w" />);

    expect(screen.getByText('it broke')).toBeTruthy();
    expect(screen.getByText('log that led to the failure')).toBeTruthy();
  });

  it('renders no past-runs list', () => {
    render(<AppletRunLog workflowName="w" />);
    expect(screen.queryByRole('button', { name: 'Past runs' })).toBeNull();
    expect(screen.queryByTestId('past-runs-badge')).toBeNull();
    cleanup();

    setRun(WorkflowRunStatus.Done, '', [{ name: '__between__', text: 'final output line' }]);
    render(<AppletRunLog workflowName="w" />);
    expect(screen.queryByRole('button', { name: 'Past runs' })).toBeNull();
    expect(screen.queryByTestId('past-runs-badge')).toBeNull();
  });
});
