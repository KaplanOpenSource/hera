import { describe, it, expect, vi, afterEach } from 'vitest';
import { render, screen, fireEvent, cleanup } from '@testing-library/react';
import { Model, TabNode } from 'flexlayout-react';
import { LayoutModel } from '../src/components/layout/LayoutModel';
import { DashboardHeader } from '../src/components/header/DashboardHeader';

vi.mock('../src/components/header/PageTitle', () => ({
  PageTitle: () => null,
}));
vi.mock('../src/components/header/ProjectChooser', () => ({
  ProjectChooser: () => null,
}));
vi.mock('../src/components/header/ProjectMenuButton', () => ({
  ProjectMenuButton: () => null,
}));
vi.mock('../src/components/header/ManageProjectsButton', () => ({
  ManageProjectsButton: () => null,
}));
vi.mock('../src/components/project/ProjectViewSettingsButton', () => ({
  ProjectViewSettingsButton: () => null,
}));

const chatTabs = (model: Model): TabNode[] => {
  const tabs: TabNode[] = [];
  model.visitNodes((node) => {
    if (node.getType() === 'tab' && node.getId() === 'chat') {
      tabs.push(node as TabNode);
    }
  });
  return tabs;
};

afterEach(() => {
  cleanup();
});

describe('LayoutModel.openOrFocusChatTab', () => {
  it('opens the chat tab in the details tabset', () => {
    const layout = LayoutModel.create(true);
    layout.openOrFocusChatTab();

    const tabs = chatTabs(layout.model);
    expect(tabs).toHaveLength(1);
    expect(tabs[0].getParent()!.getId()).toBe('details-tabset');
    expect(tabs[0].getComponent()).toBe('chat');
  });

  it('keeps one chat tab and selects it when opened again', () => {
    const layout = LayoutModel.create(true);
    layout.openOrFocusChatTab();
    layout.openOrFocusDetailsTab('config', { allDocuments: [] } as any);
    expect(chatTabs(layout.model)[0].isSelected()).toBe(false);

    layout.openOrFocusChatTab();

    const tabs = chatTabs(layout.model);
    expect(tabs).toHaveLength(1);
    expect(tabs[0].isSelected()).toBe(true);
  });

  it('opens the tab again after it was closed', () => {
    const layout = LayoutModel.create(true);
    layout.openOrFocusChatTab();
    layout.model.doAction({ type: 'FlexLayout_DeleteTab', data: { node: 'chat' } } as any);
    expect(chatTabs(layout.model)).toHaveLength(0);

    layout.openOrFocusChatTab();
    expect(chatTabs(layout.model)).toHaveLength(1);
  });
});

describe('DashboardHeader chat button', () => {
  it('calls onOpenChat when clicked', () => {
    const onOpenChat = vi.fn();
    render(<DashboardHeader onResetLayout={() => {}} onOpenChat={onOpenChat} />);

    fireEvent.click(screen.getByTestId('ChatIcon').closest('button')!);

    expect(onOpenChat).toHaveBeenCalledTimes(1);
  });
});
