import { describe, it, expect, afterEach } from 'vitest';
import { render, screen, cleanup } from '@testing-library/react';
import { AppletPageStatus } from '../src/components/applet/AppletPageStatus';
import { AppletStatusMessage } from '../src/components/applet/AppletStatusMessage';

afterEach(() => {
  cleanup();
});

describe('AppletStatusMessage', () => {
  it('shows the loading message', () => {
    render(<AppletStatusMessage status={AppletPageStatus.Loading} />);

    expect(screen.getByText('Loading applet…')).toBeTruthy();
  });

  it('shows the project not found message', () => {
    render(<AppletStatusMessage status={AppletPageStatus.NoProject} />);

    expect(screen.getByText('Project not found')).toBeTruthy();
  });

  it('shows the workflow not found message', () => {
    render(<AppletStatusMessage status={AppletPageStatus.NoDocument} />);

    expect(screen.getByText('Workflow not found')).toBeTruthy();
  });

  it('shows the not a workflow message', () => {
    render(<AppletStatusMessage status={AppletPageStatus.NotWorkflow} />);

    expect(screen.getByText('This document is not a workflow')).toBeTruthy();
  });
});
